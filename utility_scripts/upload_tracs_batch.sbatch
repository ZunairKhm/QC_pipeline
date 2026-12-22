#!/bin/bash --login
# Second half of squash_upload_batch.sh: uploads one batch's verified tracs_align image to
# Mediaflux, checks the upload, then frees the project space by deleting that batch's tars
# and the local image.
#
# Nothing is deleted unless ALL of these hold:
#   1. the image holds exactly the sample dirs named by the batch's tar list (no more, no less)
#      (make_tracs_sqfs.sbatch has already checked every file's bytes/size against the tars)
#   2. unimelb-mf-check (CRC32 + size) reports every local file in $DIR present and matching
#      on Mediaflux, with 0 missing and 0 mismatched. NB unimelb-mf-check exits 0 even when
#      files are missing or differ, so its summary lines are parsed instead of its exit code.
#
# Kept locally after deletion (small): the tar list, the image's full listing, the check CSV
# and an UPLOADED marker naming the remote collection.
#
# usage (normally submitted by squash_upload_batch.sh):
#   sbatch --export=ALL,BATCH=batch00,DIR=/path/tracs_align_squash/batch00,REMOTE=/projects/.../batch00 \
#          upload_tracs_batch.sbatch
#   KEEP_IMAGE=1 keeps the local .sqfs (tars are still deleted); KEEP_TARS=1 keeps the tars.

#SBATCH --job-name=tracs-sqfs-upload
#SBATCH --account=punim2582
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail

if [ -z "${SLURM_JOB_ID:-}" ]; then
    echo "Submit this with sbatch, not on the login node" >&2
    exit 1
fi
: "${BATCH:?set BATCH}" "${DIR:?set DIR}" "${REMOTE:?set REMOTE}"
KEEP_IMAGE=${KEEP_IMAGE:-0}
KEEP_TARS=${KEEP_TARS:-0}

IMG=$DIR/tracs_align_$BATCH.sqfs
TARS=$DIR/tracs_align_$BATCH.tars.txt
LISTING=$DIR/tracs_align_$BATCH.listing.txt.gz
CHECK_CSV=$(dirname "$DIR")/mfcheck_$BATCH.csv   # outside $DIR so it isn't itself checked

module load unimelb-mf-clients/current

[ -f "$IMG" ]  || { echo "no image $IMG" >&2; exit 1; }
[ -f "$TARS" ] || { echo "no tar list $TARS" >&2; exit 1; }

# --- 1. image holds exactly this batch's samples -------------------------------------------
xargs -a "$TARS" -n1 basename | sed 's/\.tracs\.tar$//' | sort > "$DIR/.expected_ids"
unsquashfs -ls "$IMG" | awk -F/ 'NF == 2 { print $2 }' | sort > "$DIR/.image_ids"
if ! cmp -s "$DIR/.expected_ids" "$DIR/.image_ids"; then
    echo "image sample dirs differ from the tar list:" >&2
    diff "$DIR/.expected_ids" "$DIR/.image_ids" | head -20 >&2
    exit 1
fi
nsamples=$(wc -l < "$DIR/.image_ids")
rm -f "$DIR/.expected_ids" "$DIR/.image_ids"
echo "[$(date +%T)] $IMG: $nsamples samples, matches tar list"

# full listing (path, size) kept locally and on Mediaflux so the contents stay searchable
unsquashfs -lls "$IMG" | gzip > "$LISTING"

# --- 2. upload + check ---------------------------------------------------------------------
mf_mkdir() {  # create collection $1 if missing (--create-parents is broken on this client)
    if aterm --app exec asset.exists :id "path=$1" | grep -q '"true"'; then return 0; fi
    aterm --app exec asset.create :pid "path=$(dirname "$1")" :name "$(basename "$1")" \
        :collection -unique-name-index true true
}
mf_mkdir "$(dirname "$REMOTE")"
mf_mkdir "$REMOTE"

echo "[$(date +%T)] uploading $(du -h --apparent-size "$IMG" | cut -f1) to $REMOTE"
unimelb-mf-upload --csum-check --nb-workers 8 --dest "$REMOTE" "$IMG" "$TARS" "$LISTING"

nlocal=$(find "$DIR" -maxdepth 1 -type f | wc -l)
echo "[$(date +%T)] checking $nlocal local files against $REMOTE (CRC32 + size)"
unimelb-mf-check --quiet --nb-workers 8 --direction up --output "$CHECK_CSV" "$DIR" "$REMOTE"
count() { awk -F, -v k="$1" '$3 == k { print $4 }' "$CHECK_CSV"; }
checked=$(count "Number of checked files (total):")
passed=$(count "Number of files (passed):")
missing=$(count "Number of files (missing):")
mismatch=$(count "Number of files (content mismatch):")
echo "mf-check: checked=$checked passed=$passed missing=$missing mismatch=$mismatch (local files: $nlocal)"
if [ "$checked" != "$nlocal" ] || [ "$passed" != "$nlocal" ] || [ "$missing" != 0 ] || [ "$mismatch" != 0 ]; then
    echo "Mediaflux check FAILED - nothing deleted. See $CHECK_CSV" >&2
    exit 1
fi
printf 'remote\t%s\nuploaded\t%s\nsamples\t%s\njob\t%s\n' "$REMOTE" "$(date -Is)" "$nsamples" "$SLURM_JOB_ID" \
    > "$DIR/UPLOADED"
echo "[$(date +%T)] upload verified"

# image built off-project (e.g. on scratch): keep the small records with the other batches
if [ -n "${META_DIR:-}" ] && [ "$(realpath -m "$META_DIR")" != "$(realpath -m "$DIR")" ]; then
    mkdir -p "$META_DIR"
    cp -p "$TARS" "$LISTING" "$CHECK_CSV" "$DIR/UPLOADED" "$META_DIR/"
    echo "records copied to $META_DIR"
fi

# --- 3. free the space ---------------------------------------------------------------------
if [ "$KEEP_TARS" = 1 ]; then
    echo "KEEP_TARS=1: tars left in place"
else
    freed=$(xargs -a "$TARS" stat -L -c %s | awk '{s+=$1} END {printf "%.0f", s/1e9}')
    xargs -a "$TARS" rm -f --
    echo "deleted $(wc -l < "$TARS") tars (${freed} GB)"
fi
if [ "$KEEP_IMAGE" = 1 ]; then
    echo "KEEP_IMAGE=1: $IMG left in place"
else
    rm -f "$IMG"
    echo "deleted local image $IMG (copy is at $REMOTE)"
fi
echo "done: $BATCH"
