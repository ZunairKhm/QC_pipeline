#!/bin/bash --login
# Appends extra <id>.tracs.tar files (e.g. from a rerun) to an existing tracs_align.sqfs image
# built by make_tracs_sqfs.sbatch. Same layout (<id>/... at the image root) and same checks:
# the appended samples are unpacked back out of the image and diffed byte-for-byte against the
# staged copy, their file listing (size + path) is compared to the tars' own listings, and the
# image's sample-dir count must go up by exactly the number of tars added.
# Refuses to add a sample that is already in the image. Tars are NOT deleted.
#
# mksquashfs writes a recovery file in the submit dir before appending; if the job dies mid-
# append, restore with: mksquashfs dummy $OUT -recover <recovery file>
#
# usage: sbatch --export=ALL,OUT=/path/image.sqfs,TARS="/path/a.tracs.tar /path/b.tracs.tar" \
#            append_tracs_sqfs.sbatch

#SBATCH --job-name=tracs-sqfs-append
#SBATCH --account=punim2582
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --tmp=100G
#SBATCH --time=06:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail

if [ -z "${SLURM_JOB_ID:-}" ]; then
    echo "Submit this with sbatch, not on the login node" >&2
    exit 1
fi

: "${OUT:?set OUT= to the existing image}"
: "${TARS:?set TARS= to a space-separated list of .tracs.tar files}"
CPUS=${SLURM_CPUS_PER_TASK:-1}
SQ_MEM=16G

[ -f "$OUT" ] || { echo "$OUT does not exist" >&2; exit 1; }

STAGE=${TMPDIR:-/tmp}/tracs_sqfs_append.$SLURM_JOB_ID
mkdir -p "$STAGE/chunk"
trap 'rm -rf "$STAGE"' EXIT

unsquashfs -ls "$OUT" | awk -F/ 'NF == 2 { print $2 }' | sort > "$STAGE/before_ids.txt"
nbefore=$(wc -l < "$STAGE/before_ids.txt")
echo "$OUT: $nbefore samples before append"

: > "$STAGE/expected.txt"
: > "$STAGE/new_ids.txt"
for t in $TARS; do
    id=$(basename "$t" .tracs.tar)
    if grep -qxF "$id" "$STAGE/before_ids.txt"; then
        echo "$id is already in $OUT - not appending" >&2
        exit 1
    fi
    top=$(tar -tf "$t" | cut -d/ -f1 | sort -u)
    if [ "$top" != "$id" ]; then
        echo "$t: expected only $id/ inside, found: $top" >&2
        exit 1
    fi
    tar -tvf "$t" | awk '$1 ~ /^-/ { print $3, $6 }' >> "$STAGE/expected.txt"
    tar -xf "$t" -C "$STAGE/chunk"
    echo "$id" >> "$STAGE/new_ids.txt"
done
nnew=$(wc -l < "$STAGE/new_ids.txt")

echo "[$(date +%T)] appending $nnew samples, $(du -sh "$STAGE/chunk" | cut -f1)"
mksquashfs "$STAGE/chunk" "$OUT" -processors "$CPUS" -mem "$SQ_MEM" -no-progress -quiet

# byte-for-byte check of the appended samples
unsquashfs -d "$STAGE/verify" -p "$CPUS" -no-progress -q -ef "$STAGE/new_ids.txt" "$OUT" > /dev/null
if ! diff -r -q "$STAGE/chunk" "$STAGE/verify"; then
    echo "appended contents differ from the tars" >&2
    exit 1
fi
echo "[$(date +%T)] appended and verified byte-for-byte"

# listing check for the new samples, and nothing else changed in the sample set
unsquashfs -lls "$OUT" | awk '$1 ~ /^-/ { sub(/^squashfs-root\//, "", $6); print $3, $6 }' \
    | awk 'NR == FNR { want[$1] = 1; next } { split($2, p, "/"); if (p[1] in want) print }' \
        "$STAGE/new_ids.txt" - | sort > "$STAGE/actual.txt"
sort -o "$STAGE/expected.txt" "$STAGE/expected.txt"
if ! cmp -s "$STAGE/expected.txt" "$STAGE/actual.txt"; then
    echo "image listing for new samples differs from the tars:" >&2
    diff "$STAGE/expected.txt" "$STAGE/actual.txt" | head -20 >&2
    exit 1
fi
nafter=$(unsquashfs -ls "$OUT" | awk -F/ 'NF == 2' | wc -l)
if [ "$nafter" -ne $(( nbefore + nnew )) ]; then
    echo "image has $nafter sample dirs, expected $(( nbefore + nnew ))" >&2
    exit 1
fi

unsquashfs -s "$OUT" | grep -E 'Compression|Filesystem size|Number of inodes'
echo "done: $nbefore + $nnew = $nafter samples, $(wc -l < "$STAGE/expected.txt") new files, all verified"
echo "tars left in place - remove them once you are happy with $OUT"
