#!/bin/bash --login
# Uploads the small per-dataset results (everything except tracs_align, which goes up as
# squashfs images via squash_upload_batch.sh) to Mediaflux longmeta_project/<dataset>/,
# keeping the subfolder layout, then checks every file with unimelb-mf-check (CRC32 + size).
# Nothing is deleted locally.
#
# usage: sbatch utility_scripts/upload_small_results.sbatch            (from QC_pipeline/)
#   DATASETS="metalog_cohort hadza" (default)
#   Each dataset uploads whichever of $SUBDIRS exist, plus results_<ds>/sample_manifest*.tsv.

#SBATCH --job-name=small-results-upload
#SBATCH --account=punim2582
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail

if [ -z "${SLURM_JOB_ID:-}" ]; then
    echo "Submit this with sbatch, not on the login node" >&2
    exit 1
fi

PIPE=/data/gpfs/projects/punim2582/QC_pipeline
REMOTE_ROOT=/projects/proj-5260_ongoing_project_data-1128.4.1205/longmeta_project
DATASETS=${DATASETS:-metalog_cohort hadza}
SUBDIRS=(fastp_log merge_logs metadata sylph_profile)
WORK=${TMPDIR:-/tmp}/small_upload.$SLURM_JOB_ID
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

module load unimelb-mf-clients/current

mf_mkdir() {  # create collection $1 if missing (--create-parents is broken on this client)
    if aterm --app exec asset.exists :id "path=$1" | grep -q '"true"'; then return 0; fi
    aterm --app exec asset.create :pid "path=$(dirname "$1")" :name "$(basename "$1")" \
        :collection -unique-name-index true true
}

# check local dir $1 against remote collection $2; NB mf-check exits 0 even on missing/mismatch
failures=0
check() {
    local src=$1 dest=$2 csv=$WORK/check_$RANDOM.csv
    local nlocal; nlocal=$(find "$src" -type f | wc -l)
    unimelb-mf-check --quiet --nb-workers 8 --direction up --output "$csv" "$src" "$dest"
    count() { awk -F, -v k="$1" '$3 == k { print $4 }' "$csv"; }
    local checked passed missing mismatch
    checked=$(count "Number of checked files (total):")
    passed=$(count "Number of files (passed):")
    missing=$(count "Number of files (missing):")
    mismatch=$(count "Number of files (content mismatch):")
    echo "  check $src -> $dest: local=$nlocal checked=$checked passed=$passed missing=$missing mismatch=$mismatch"
    if [ "$checked" != "$nlocal" ] || [ "$passed" != "$nlocal" ] || [ "$missing" != 0 ] || [ "$mismatch" != 0 ]; then
        echo "  CHECK FAILED for $src" >&2
        cp "$csv" "$PIPE/mfcheck_small_FAILED_$(basename "$src")_$SLURM_JOB_ID.csv"
        failures=$((failures + 1))
    fi
}

for ds in $DATASETS; do
    res=$PIPE/results_$ds
    dest=$REMOTE_ROOT/$ds
    [ -d "$res" ] || { echo "no $res" >&2; exit 1; }
    echo "[$(date +%T)] === $ds -> $dest"
    mf_mkdir "$dest"

    srcs=()
    for s in "${SUBDIRS[@]}"; do
        if [ -d "$res/$s" ]; then srcs+=("$res/$s"); fi
    done
    manifests=("$res"/sample_manifest*.tsv)
    echo "uploading: ${srcs[*]##*/} + ${#manifests[@]} manifests"
    unimelb-mf-upload --csum-check --nb-workers 8 --dest "$dest" "${srcs[@]}" "${manifests[@]}"

    echo "[$(date +%T)] verifying $ds"
    for s in "${srcs[@]}"; do check "$s" "$dest/$(basename "$s")"; done
    # manifests sit at the collection root: check a copy of just them against it
    mdir=$WORK/manifests_$ds
    mkdir -p "$mdir" && cp -p "${manifests[@]}" "$mdir/"
    check "$mdir" "$dest"
done

if [ "$failures" -gt 0 ]; then
    echo "$failures check(s) FAILED - see mfcheck_small_FAILED_*.csv in $PIPE" >&2
    exit 1
fi
echo "[$(date +%T)] all uploads verified: $DATASETS"
