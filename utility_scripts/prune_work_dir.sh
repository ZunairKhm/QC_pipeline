#!/bin/bash
# Delete task dirs in a batch's work dir that -resume will never reuse:
#   - attempts that never completed in any run (failed / aborted / killed / retried), which
#     keep their partial outputs - a timed-out KINGFISHER_GET left a 50GB .sra plus 216GB of
#     uncompressed fastq behind (batch16, ERR9669100);
#   - completed task dirs superseded by a later run's dir for the same process + tag (e.g. a
#     sample re-downloaded in a later run gets new downstream task hashes, orphaning the old
#     FASTP/TRACS dirs).
# Uses `nextflow log` from the batch's launch dir, so only dirs Nextflow knows about are touched,
# and only paths inside the given work dir are ever removed.
#
# usage: prune_work_dir.sh <launch_dir> <work_dir> [--dry-run]
# Needs the Nextflow module loaded and NXF_HOME set as in run_batches.sbatch. Do not run it
# while a nextflow run is active in <launch_dir>.

set -uo pipefail

launch=${1:?launch dir}
work=${2:?work dir}
dry=${3:-}
work=${work%/}

[ -d "$launch/.nextflow" ] && [ -d "$work" ] || exit 0
cd "$launch" || exit 1

runs=$(nextflow log -q 2>/dev/null)   # run names, oldest first
[ -n "$runs" ] || exit 0

for r in $runs; do
    nextflow log "$r" -f workdir,process,tag,status 2>/dev/null | sed "s/^/$r\t/"
done | awk -F'\t' -v work="$work/" '
    index($2, work) != 1 { next }                       # never touch anything outside work
    { seen[$2] = 1 }
    $5 == "COMPLETED" || $5 == "CACHED" {
        ok[$2] = 1
        # runs are in chronological order, so the last ok dir per process+tag is the live one
        if ($4 != "" && $4 != "-") latest[$3 "\t" $4] = $2
        key[$2] = $3 "\t" $4
    }
    END {
        for (d in seen) {
            if (!(d in ok)) { print d; continue }
            k = key[d]
            if ((k in latest) && latest[k] != d) print d
        }
    }' | sort -u > "${TMPDIR:-/tmp}/prune_$$.txt"

n=$(wc -l < "${TMPDIR:-/tmp}/prune_$$.txt")
echo "prune: $n stale task dir(s) in $work"
while read -r d; do
    [ -d "$d" ] || continue
    if [ "$dry" = "--dry-run" ]; then
        echo "would remove $d"
    else
        rm -rf -- "$d"
    fi
done < "${TMPDIR:-/tmp}/prune_$$.txt"
rm -f "${TMPDIR:-/tmp}/prune_$$.txt"
