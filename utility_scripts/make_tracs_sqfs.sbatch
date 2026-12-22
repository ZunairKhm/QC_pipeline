#!/bin/bash --login
# Packs every results/tracs_align/<id>.tracs.tar into one gzip squashfs image, with each
# sample's directory at the image root (<id>/...), matching the untarred layout.
#
# mksquashfs 4.4 can't read tar input, so tars are extracted in chunks to node-local disk and
# appended to the image one chunk at a time - only the image itself ever lands on GPFS (one
# file against the project's 500k file quota). After each append, that chunk is unpacked back
# out of the image and diffed byte-for-byte against the staged copy. At the end the image's
# full listing (path + size of every file) is checked against the tars' own listings.
# The tars are NOT deleted - remove them yourself once you are happy with the image.
#
# Not resumable: if it fails, delete the partial image and resubmit.
#
# usage: sbatch make_tracs_sqfs.sbatch
#   env overrides (for testing): SRC=dir OUT=image LIMIT=n (only the n smallest tars)
#                                CHUNK_GB=n (staging chunk size)
#   TARLIST=file: pack exactly the tars listed in file (one path per line) instead of every
#                 tar in SRC - used by squash_upload_batch.sh to make one image per batch

#SBATCH --job-name=tracs-sqfs
#SBATCH --account=punim2582
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32  
#SBATCH --mem=64G
#SBATCH --tmp=300G
#SBATCH --time=2-00:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail

if [ -z "${SLURM_JOB_ID:-}" ]; then
    echo "Submit this with sbatch, not on the login node" >&2
    exit 1
fi

PIPE=/data/gpfs/projects/punim2582/QC_pipeline
SRC=${SRC:-$PIPE/results/tracs_align}
OUT=${OUT:-$PIPE/results/tracs_align.sqfs}
LIMIT=${LIMIT:-0}
# staging holds a chunk twice (extracted + verify copy), so keep 2x this under --tmp
CHUNK_GB=${CHUNK_GB:-120}
CPUS=${SLURM_CPUS_PER_TASK:-1}
# mksquashfs sizes its caches from the node's physical RAM, not the job's grant
SQ_MEM=16G
# same settings as the other results images
SQ_COMP=(-comp gzip -Xcompression-level 3)

STAGE=${TMPDIR:-/tmp}/tracs_sqfs.$SLURM_JOB_ID
mkdir -p "$STAGE"
trap 'rm -rf "$STAGE"' EXIT

if [ -e "$OUT" ]; then
    echo "$OUT already exists - delete it (or set OUT=) before running" >&2
    exit 1
fi

# tars to pack, smallest first when LIMIT is set (for quick tests)
if [ -n "${TARLIST:-}" ]; then
    grep -v '^[[:space:]]*$' "$TARLIST" > "$STAGE/tars.txt"
    while read -r t; do
        [ -f "$t" ] || { echo "TARLIST: $t not found" >&2; exit 1; }
    done < "$STAGE/tars.txt"
elif [ "$LIMIT" -gt 0 ]; then
    ls -1S -r "$SRC"/*.tracs.tar | awk -v n="$LIMIT" 'NR <= n' > "$STAGE/tars.txt"
else
    ls -1 "$SRC"/*.tracs.tar > "$STAGE/tars.txt"
fi
ntars=$(wc -l < "$STAGE/tars.txt")
total_b=$(xargs -a "$STAGE/tars.txt" stat -L -c %s | awk '{s+=$1} END {printf "%d", s}')
total_gb=$(( total_b / 1000000000 + 1 ))

# worst case the image is no smaller than the tars (most of the bytes are already .gz)
out_dir=$(dirname "$OUT")
free_gb=$(df --block-size=1000000000 --output=avail "$out_dir" | tail -1 | tr -d ' ')
echo "$ntars tars, ${total_gb} GB -> $OUT (${free_gb} GB free in $out_dir)"
if [ "$free_gb" -lt $(( total_gb + total_gb / 20 + 50 )) ]; then
    echo "not enough space for the image in $out_dir" >&2
    exit 1
fi
stage_free_gb=$(df --block-size=1000000000 --output=avail "$STAGE" | tail -1 | tr -d ' ')
echo "staging in $STAGE (${stage_free_gb} GB free), chunks of ~${CHUNK_GB} GB"

# expected listing of regular files ("size path") from the tars themselves
: > "$STAGE/expected.txt"

chunk_n=0
pack_chunk() {
    local chunk=$STAGE/chunk verify=$STAGE/verify
    chunk_n=$((chunk_n + 1))
    local extra=()
    [ -e "$OUT" ] || extra=("${SQ_COMP[@]}")   # compressor is fixed when the image is created
    echo "[$(date +%T)] chunk $chunk_n: $(ls "$chunk" | wc -l) samples, $(du -sh "$chunk" | cut -f1)"
    mksquashfs "$chunk" "$OUT" "${extra[@]}" -processors "$CPUS" -mem "$SQ_MEM" -no-progress -quiet

    # unpack just this chunk's samples back out of the image and compare byte-for-byte
    ls "$chunk" > "$STAGE/chunk_ids.txt"
    unsquashfs -d "$verify" -p "$CPUS" -no-progress -q -ef "$STAGE/chunk_ids.txt" "$OUT" > /dev/null
    if ! diff -r -q "$chunk" "$verify"; then
        echo "chunk $chunk_n: image contents differ from the tars - stopping" >&2
        exit 1
    fi
    echo "[$(date +%T)] chunk $chunk_n: appended and verified"
    rm -rf "$chunk" "$verify"
}

chunk_b=0
mkdir -p "$STAGE/chunk"
while read -r t; do
    id=$(basename "$t" .tracs.tar)
    # each tar holds a single <id>/ directory; anything else would land at the image root
    top=$(tar -tf "$t" | cut -d/ -f1 | sort -u)
    if [ "$top" != "$id" ]; then
        echo "$t: expected only $id/ inside, found: $top" >&2
        exit 1
    fi
    tar -tvf "$t" | awk '$1 ~ /^-/ { print $3, $6 }' >> "$STAGE/expected.txt"
    tar -xf "$t" -C "$STAGE/chunk"
    chunk_b=$(( chunk_b + $(stat -L -c %s "$t") ))
    if [ "$chunk_b" -ge $(( CHUNK_GB * 1000000000 )) ]; then
        pack_chunk
        mkdir -p "$STAGE/chunk"
        chunk_b=0
    fi
done < "$STAGE/tars.txt"
[ -n "$(ls -A "$STAGE/chunk")" ] && pack_chunk

# whole-image check: every file from every tar present with the right size, nothing extra
unsquashfs -lls "$OUT" | awk '$1 ~ /^-/ { sub(/^squashfs-root\//, "", $6); print $3, $6 }' \
    | sort > "$STAGE/actual.txt"
sort -o "$STAGE/expected.txt" "$STAGE/expected.txt"
if ! cmp -s "$STAGE/expected.txt" "$STAGE/actual.txt"; then
    echo "image listing differs from the tars:" >&2
    diff "$STAGE/expected.txt" "$STAGE/actual.txt" | head -20 >&2
    exit 1
fi
nsamples=$(unsquashfs -ls "$OUT" | awk -F/ 'NF == 2' | wc -l)
if [ "$nsamples" -ne "$ntars" ]; then
    echo "image has $nsamples sample dirs, expected $ntars" >&2
    exit 1
fi

unsquashfs -s "$OUT" | grep -E 'Compression|compression-level|Filesystem size|Number of inodes'
echo "done: $ntars samples, $(wc -l < "$STAGE/expected.txt") files, $(du -h --apparent-size "$OUT" | cut -f1) image, all verified"
echo "tars left in place (${TARLIST:-$SRC}) - remove them once you are happy with $OUT"
