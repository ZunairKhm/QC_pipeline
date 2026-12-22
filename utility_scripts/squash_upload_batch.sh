#!/bin/bash
# Squash -> verify -> upload to Mediaflux -> delete, one finished batch at a time.
#
# For each batch given, submits two jobs:
#   make_tracs_sqfs.sbatch    packs that batch's tars into tracs_align_squash/batchNN/
#                             tracs_align_batchNN.sqfs, verifying every chunk byte-for-byte
#   upload_tracs_batch.sbatch uploads it, checks the upload with unimelb-mf-check, then deletes
#                             the batch's tars and the local image
# Each job only starts if the previous one succeeded (afterok), and batch N+1's squash waits for
# batch N's delete, so only one batch's image is ever on GPFS at a time. Any failure stops the
# rest of the chain; nothing is deleted for a batch unless both its checks passed.
#
# The batch's tars are the tracs_align == PASS rows of results_$DATASET/sample_manifest.batchNN.tsv,
# and the batch must be finished (runs/$DATASET/batchNN/DONE), so a batch the pipeline is still
# writing is never touched.
#
# usage: utility_scripts/squash_upload_batch.sh 00 01 02 ...      (run on the login node)
#   DATASET=metalog_cohort (default)  KEEP_IMAGE=1 / KEEP_TARS=1 are passed to the upload job
#   AFTER=<jobid> makes the first batch wait for an existing job (to extend a running chain)
#   SQ_ROOT=dir   build the images somewhere else (e.g. scratch). The small records (tar list,
#                 listing, mf-check CSV, UPLOADED) are copied back to
#                 results_$DATASET/tracs_align_squash/batchNN by the upload job.
#   CHAINS=n      split the batches round-robin into n independent chains (default 1). Only
#                 do this if SQ_ROOT has room for n images at once.
#   SQ_OPTS="..." / UP_OPTS="..."  extra sbatch options for the squash / upload jobs,
#                 e.g. SQ_OPTS="--cpus-per-task=16 --mem=32G --time=4:00:00"

set -euo pipefail

PIPE=/data/gpfs/projects/punim2582/QC_pipeline
DATASET=${DATASET:-metalog_cohort}
RES=$PIPE/results_$DATASET
RUNS=$PIPE/runs/$DATASET
META_ROOT=$RES/tracs_align_squash
SQ_ROOT=${SQ_ROOT:-$META_ROOT}
CHAINS=${CHAINS:-1}
read -r -a SQ_EXTRA <<< "${SQ_OPTS:-}"
read -r -a UP_EXTRA <<< "${UP_OPTS:-}"
REMOTE_ROOT=/projects/proj-5260_ongoing_project_data-1128.4.1205/longmeta_project/tracs_align_squash/$DATASET
U=$PIPE/utility_scripts

[ $# -gt 0 ] || { echo "usage: $0 00 01 ... (batch numbers)" >&2; exit 1; }

# check every batch before submitting anything
declare -a BATCHES
for n in "$@"; do
    b=$(printf 'batch%02d' "$((10#$n))")
    dir=$SQ_ROOT/$b
    manifest=$RES/sample_manifest.$b.tsv
    [ -f "$RUNS/$b/DONE" ] || { echo "$b: not finished ($RUNS/$b/DONE missing)" >&2; exit 1; }
    [ -f "$manifest" ]     || { echo "$b: no $manifest" >&2; exit 1; }
    for d in "$dir" "$META_ROOT/$b"; do
        [ -e "$d/UPLOADED" ] && { echo "$b: already uploaded ($d/UPLOADED)" >&2; exit 1; }
    done
    [ -e "$dir/tracs_align_$b.sqfs" ] && { echo "$b: $dir/tracs_align_$b.sqfs exists - delete it or upload it first" >&2; exit 1; }
    BATCHES+=("$b")
done

declare -a DEPS   # last job of each chain
DEPS[0]=${AFTER:-}
cd "$PIPE"   # slurm logs land here, next to the other slurm-tracs-sqfs-*.out
i=0
for b in "${BATCHES[@]}"; do
    c=$(( i % CHAINS )); i=$((i + 1))
    dep=${DEPS[$c]:-}
    dir=$SQ_ROOT/$b
    mkdir -p "$dir"
    tars=$dir/tracs_align_$b.tars.txt
    awk -F'\t' -v d="$RES/tracs_align" 'NR > 1 && $6 == "PASS" { print d "/" $1 ".tracs.tar" }' \
        "$RES/sample_manifest.$b.tsv" > "$tars"
    missing=0
    while read -r t; do [ -f "$t" ] || { echo "$b: missing $t" >&2; missing=1; }; done < "$tars"
    [ "$missing" = 0 ] || exit 1
    gb=$(xargs -a "$tars" stat -L -c %s | awk '{s+=$1} END {printf "%.0f", s/1e9}')

    dep_arg=()
    [ -n "$dep" ] && dep_arg=(--dependency="afterok:$dep" --kill-on-invalid-dep=yes)
    sq=$(sbatch --parsable "${dep_arg[@]}" "${SQ_EXTRA[@]}" \
        --export=ALL,TARLIST="$tars",OUT="$dir/tracs_align_$b.sqfs" \
        "$U/make_tracs_sqfs.sbatch")
    up=$(sbatch --parsable --dependency="afterok:$sq" --kill-on-invalid-dep=yes "${UP_EXTRA[@]}" \
        --export=ALL,BATCH="$b",DIR="$dir",REMOTE="$REMOTE_ROOT/$b",META_DIR="$META_ROOT/$b" \
        "$U/upload_tracs_batch.sbatch")
    echo "$b: chain $c, $(wc -l < "$tars") tars, ${gb} GB  ->  squash job $sq, upload+delete job $up"
    DEPS[$c]=$up
done
echo "submitted; last job of each chain: ${DEPS[*]} (extend one later with AFTER=<jobid>)"
