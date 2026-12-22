#!/bin/bash --login
# Spartan head job: runs the pipeline over batches/batchNN.txt one batch at a time, so scratch
# only ever holds one batch's intermediates. Each batch gets its own work dir, deleted once
# the batch finishes, and its own launch dir (runs/batchNN) so -resume picks up that batch.
#
# Re-submitting is safe: finished batches are skipped (runs/batchNN/DONE), and an interrupted
# batch resumes from its work dir.
#
# usage: sbatch run_batches.sbatch [first_batch] [last_batch]     e.g. sbatch run_batches.sbatch 3 5
#
# For another dataset, set DATASET: batches are read from batches_$DATASET/ (make_batches.py
# output), and launch dirs, work dirs and results get their own $DATASET paths so they cannot
# collide with another dataset's batchNN.     e.g. DATASET=olsson sbatch run_batches.sbatch

#SBATCH --job-name=qc-batches-head
#SBATCH --account=punim2582
#SBATCH --partition=sapphire
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=30-00:00:00
#SBATCH --output=slurm-%x-%j.out

set -uo pipefail

if [ -z "${SLURM_JOB_ID:-}" ]; then
    echo "Submit this with sbatch, not on the login node" >&2
    exit 1
fi

PIPE=/data/gpfs/projects/punim2582/QC_pipeline
SCRATCH_ROOT=/data/scratch/projects/punim2582/$USER
DATASET=${DATASET:-}
if [ -n "$DATASET" ]; then
    BATCH_DIR=$PIPE/batches_$DATASET
    RUNS_DIR=$PIPE/runs/$DATASET
    WORK_ROOT=$SCRATCH_ROOT/work/$DATASET
    OUTDIR_ARG="--outdir $PIPE/results_$DATASET"
else
    BATCH_DIR=$PIPE/batches
    RUNS_DIR=$PIPE/runs
    WORK_ROOT=$SCRATCH_ROOT/work
    OUTDIR_ARG=""
fi
FIRST=${1:-0}
LAST=${2:-$(( $(ls "$BATCH_DIR"/batch*.txt | wc -l) - 1 ))}

# stages to run - deacon/nohuman/kraken2 stay off (their defaults)
PIPELINE_ARGS="--runtracsalign true"

# peak scratch per batch is ~this many times its raw download (olsson batch00 hit >3.65x)
SCRATCH_FACTOR=4

module load Nextflow/25.10.4
module load GCCcore/13.3.0 Apptainer/1.4.5
export NXF_OPTS="-Xms1g -Xmx4g"
export NXF_HOME=$PIPE/.nextflow-home
export APPTAINER_TMPDIR=$SCRATCH_ROOT/apptainer_tmp
mkdir -p "$APPTAINER_TMPDIR"

# free GB on the project's scratch quota, or empty if it can't be read
scratch_free_gb() {
    # df reports the project's scratch quota live; check_scratch_usage is a cached report that
    # can lag deletions by hours. Decimal GB, to match raw_gb in batches.tsv.
    df --block-size=1000000000 --output=avail /data/scratch/projects/punim2582 2>/dev/null | tail -1 | tr -d ' '
}

for i in $(seq "$FIRST" "$LAST"); do
    b=$(printf 'batch%02d' "$i")
    list=$BATCH_DIR/$b.txt
    launch=$RUNS_DIR/$b
    work=$WORK_ROOT/$b

    [ -f "$list" ] || { echo "$b: no $list, stopping"; break; }
    if [ -f "$launch/DONE" ]; then echo "$b: already done, skipping"; continue; fi

    # A resumed batch's work dir still holds every failed/retried attempt of the previous runs
    # (batch16: >1.2TB of dead KINGFISHER_GET/TRACS_ALIGN dirs, which filled scratch on resume).
    # -resume never reuses those, so drop them before starting.
    if [ -d "$work" ]; then
        "$PIPE/utility_scripts/prune_work_dir.sh" "$launch" "$work"
    fi

    raw_gb=$(awk -v b="$b" '$1 == b { print $3 }' "$BATCH_DIR/batches.tsv")
    free_gb=$(scratch_free_gb)
    need_gb=$(awk -v r="$raw_gb" -v f="$SCRATCH_FACTOR" 'BEGIN { printf "%d", r * f }')
    echo "$b: $(wc -l < "$list") runs, ${raw_gb} GB raw, needs ~${need_gb} GB scratch, ${free_gb:-unknown} GB free"
    # GPFS frees a deleted work dir in the background, so right after the previous batch's
    # rm -rf the quota still counts it (batch03 was refused at 3522/3793 GB, with 4001 free a
    # few minutes later). Give the freed space up to 30 min to show up before giving up.
    waited=0
    while [ -n "$free_gb" ] && [ ! -d "$work" ] && [ "${free_gb%.*}" -lt "$need_gb" ] && [ $waited -lt 30 ]; do
        sleep 120; waited=$(( waited + 2 ))
        free_gb=$(scratch_free_gb)
        echo "$b: ${free_gb:-unknown} GB free after ${waited} min"
    done
    # a batch already partly in its work dir counts against free space, so only check fresh ones
    if [ -n "$free_gb" ] && [ ! -d "$work" ] && [ "${free_gb%.*}" -lt "$need_gb" ]; then
        echo "$b: not enough scratch - free some space or re-batch with a smaller --budget-gb" >&2
        exit 1
    fi
    check_project_usage 2>/dev/null | grep punim2582

    # per-batch download walltime / node-local disk (batch<TAB>time<TAB>tmp_gb), for batches of
    # very large samples that would otherwise time out or run out of /tmp on the first attempt
    DL_ARGS=""
    if [ -f "$BATCH_DIR/download_overrides.tsv" ]; then
        DL_ARGS=$(awk -F'\t' -v b="$b" '$1 == b { print "--kingfisher_time " $2 " --kingfisher_tmp_gb " $3 }' \
            "$BATCH_DIR/download_overrides.tsv")
        [ -n "$DL_ARGS" ] && echo "$b: download overrides: $DL_ARGS"
    fi

    mkdir -p "$launch"
    cd "$launch" || exit 1
    nextflow run "$PIPE/main.nf" -profile spartan \
        --kingfisher "$list" \
        --run_label "$b" \
        $PIPELINE_ARGS $OUTDIR_ARG $DL_ARGS \
        -work-dir "$work" \
        -resume
    # no -with-trace: it makes every task need `ps` inside its container, and the tracs
    # image has none (fails in ~1ms). Task durations are still in `nextflow log` from $launch.
    rc=$?

    if [ $rc -ne 0 ]; then
        # keep the work dir so a re-submit resumes this batch instead of re-downloading it,
        # but drop the attempts -resume will not reuse so they don't sit on scratch meanwhile
        "$PIPE/utility_scripts/prune_work_dir.sh" "$launch" "$work"
        echo "$b: nextflow exited $rc - stopping, work kept at $work" >&2
        exit $rc
    fi

    touch DONE
    rm -rf "$work"
    echo "$b: done, work dir removed"
done
