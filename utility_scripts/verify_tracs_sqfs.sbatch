#!/bin/bash --login
# Cross-checks tracs_align.sqfs images against the <id>.tracs.tar folders they were built from.
# For each image: the set of sample dirs must equal the set of tars, and the full listing
# (regular files with size, directories, symlinks with target) must match exactly in both
# directions - nothing missing from the image, nothing in the image that no tar contains.
# Read-only: touches neither the images nor the tars.
#
# usage: sbatch --export=ALL,PAIRS="image1.sqfs:tardir1[+tardir2] image2.sqfs:tardir3" \
#            verify_tracs_sqfs.sbatch

#SBATCH --job-name=tracs-sqfs-verify
#SBATCH --account=punim2582
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --tmp=20G
#SBATCH --time=08:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail

if [ -z "${SLURM_JOB_ID:-}" ]; then
    echo "Submit this with sbatch, not on the login node" >&2
    exit 1
fi
: "${PAIRS:?set PAIRS=\"image.sqfs:tardir[+tardir] ...\"}"

STAGE=${TMPDIR:-/tmp}/tracs_sqfs_verify.$SLURM_JOB_ID
mkdir -p "$STAGE"
trap 'rm -rf "$STAGE"' EXIT

# normalise "perms owner size date time path [-> target]" lines (tar -tv and unsquashfs -lls
# share this layout) to "type<TAB>size<TAB>path[<TAB>target]"; size only kept for regular files
norm() {
    awk -v strip="$1" '{
        t = substr($1, 1, 1); size = (t == "-") ? $3 : "";
        line = $0; for (i = 1; i <= 5; i++) sub(/^[^ ]+ +/, "", line);
        target = ""; if (t == "l" && (k = index(line, " -> ")) > 0) { target = substr(line, k + 4); line = substr(line, 1, k - 1) }
        if (strip != "") { if (line == strip) next; sub("^" strip "/", "", line) }
        sub(/\/$/, "", line);
        print t "\t" size "\t" line (target != "" ? "\t" target : "")
    }'
}

overall=0
for pair in $PAIRS; do
    img=${pair%%:*}; dirs=${pair#*:}
    echo "=== $img"
    echo "    vs ${dirs//+/ }"
    : > "$STAGE/expected.txt"; : > "$STAGE/tar_ids.txt"
    ntar=0
    for d in ${dirs//+/ }; do
        for t in "$d"/*.tracs.tar; do
            basename "$t" .tracs.tar >> "$STAGE/tar_ids.txt"
            tar -tvf "$t" | norm "" >> "$STAGE/expected.txt"
            ntar=$((ntar + 1))
        done
    done
    sort -o "$STAGE/expected.txt" "$STAGE/expected.txt"
    sort -o "$STAGE/tar_ids.txt" "$STAGE/tar_ids.txt"
    unsquashfs -lls "$img" | grep -E '^[-dlcbps][-rwxsStT]{9}' | norm squashfs-root | sort > "$STAGE/actual.txt"
    awk -F'\t' '$1 == "d" && $3 !~ /\// { print $3 }' "$STAGE/actual.txt" | sort > "$STAGE/img_ids.txt"

    ok=1
    dup=$(uniq -d "$STAGE/tar_ids.txt" | head)
    [ -n "$dup" ] && { echo "  FAIL duplicate sample ids across tar dirs: $dup"; ok=0; }
    miss_s=$(comm -23 "$STAGE/tar_ids.txt" "$STAGE/img_ids.txt" | wc -l)
    extra_s=$(comm -13 "$STAGE/tar_ids.txt" "$STAGE/img_ids.txt" | wc -l)
    miss_f=$(comm -23 "$STAGE/expected.txt" "$STAGE/actual.txt" | wc -l)
    extra_f=$(comm -13 "$STAGE/expected.txt" "$STAGE/actual.txt" | wc -l)
    echo "  tars: $ntar   image sample dirs: $(wc -l < "$STAGE/img_ids.txt")"
    echo "  entries in tars: $(wc -l < "$STAGE/expected.txt")   in image: $(wc -l < "$STAGE/actual.txt")"
    echo "  regular files: tars $(awk -F'\t' '$1=="-"' "$STAGE/expected.txt" | wc -l), image $(awk -F'\t' '$1=="-"' "$STAGE/actual.txt" | wc -l);" \
         "bytes: tars $(awk -F'\t' '$1=="-"{s+=$2} END{printf "%d", s}' "$STAGE/expected.txt"), image $(awk -F'\t' '$1=="-"{s+=$2} END{printf "%d", s}' "$STAGE/actual.txt")"
    if [ "$miss_s$extra_s$miss_f$extra_f" != "0000" ]; then
        ok=0
        echo "  FAIL samples missing from image: $miss_s, samples only in image: $extra_s"
        echo "  FAIL entries missing from image / wrong size: $miss_f, entries only in image: $extra_f"
        echo "  -- first differences (< tars only, > image only):"
        diff "$STAGE/expected.txt" "$STAGE/actual.txt" | grep '^[<>]' | head -20 | sed 's/^/    /' || true
    fi
    if [ "$ok" = 1 ]; then echo "  PASS"; else overall=1; fi
done
exit $overall
