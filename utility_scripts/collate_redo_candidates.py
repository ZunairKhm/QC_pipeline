#!/usr/bin/env python3
"""Collate samples that failed a batched QC run and say which are worth re-running.

For each batch it compares the units the batch was meant to process (metadata/units.batchNN.tsv)
with what finished (sample_manifest.batchNN.tsv), takes the exit status of each ignored task from
that batch's section of the run_batches.sbatch head-job logs, and classifies every unit that did
not PASS every stage:

  REDO     transient/resource failure (walltime, OOM, one run of a multi-run unit missing)
  CHECK    download failed every attempt - check ENA availability before redoing
  EXCLUDE  data issue that a re-run won't fix (layout mismatch, ~0 reads after fastp)
  INVESTIGATE  failed with no recorded cause

usage: collate_redo_candidates.py RESULTS_DIR OUT_PREFIX SLURM_LOG [SLURM_LOG ...]
  e.g. collate_redo_candidates.py results_hadza redo_hadza slurm-qc-batches-head-37202991.out

Writes OUT_PREFIX.tsv (one row per failed unit) and OUT_PREFIX.retry_runs.txt (run accessions of
the REDO/CHECK units, one per line - a batch list run_batches.sbatch / --kingfisher can take).
Pass the logs in submission order: a resumed batch's later log overrides the earlier one.
"""
import csv
import glob
import json
import os
import re
import sys

LOW_READS = 1000  # reads after fastp below this = effectively empty
GATHER_SHALLOW = 5_000_000  # TRACS_GATHER exit 1 below this = no references found, not a bug
KILLED = -1  # "terminated for an unknown reason" (killed by Slurm/node, no exit status)

BATCH_HDR = re.compile(r'^(batch\d+): \d+ runs,')
NOTE = re.compile(r'Process `([A-Z0-9_]+) \(([^)]*)\)` terminated (?:with an error exit status \((\d+)\)|for an unknown reason)[^`]*?-- Error is ignored')


def read_tsv(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def parse_logs(logs):
    """batch -> {(process, tag): exit} from the last log section seen for each batch."""
    per_batch = {}
    for log in logs:
        batch, seen = None, {}
        with open(log, errors='replace') as f:
            for line in f:
                m = BATCH_HDR.match(line)
                if m:
                    if batch:
                        per_batch[batch] = seen
                    batch, seen = m.group(1), {}
                    continue
                if batch and 'Error is ignored' in line:
                    for p, tag, rc in NOTE.findall(line):
                        seen[(p, tag)] = int(rc) if rc else KILLED
        if batch:
            per_batch[batch] = seen
    return per_batch


def fastp_reads(results, unit):
    path = os.path.join(results, 'fastp_log', f'{unit}.fastp.json')
    try:
        with open(path) as f:
            return json.load(f)['summary']['after_filtering']['total_reads']
    except (OSError, KeyError, ValueError):
        return None


def classify(unit, row, fails, runs, reads):
    """-> (failed_step, reason, action)"""
    def is_signal(rc):
        return 130 <= rc <= 145

    if row is None:  # never reached the manifest: every download, or the merge, failed
        if ('MERGE_RUNS', unit) in fails:
            return 'MERGE_RUNS', f'merge failed (exit {fails[("MERGE_RUNS", unit)]}) - layout mismatch across runs', 'EXCLUDE (data issue)'
        dl =[(r, fails[('KINGFISHER_GET', r)]) for r in runs if ('KINGFISHER_GET', r) in fails]
        codes = sorted({rc for _, rc in dl})
        if any(is_signal(rc) for rc in codes):
            return 'KINGFISHER_GET', f'download hit walltime/killed (exit {codes})', 'REDO with longer time limit'
        if codes:
            return 'KINGFISHER_GET', f'download failed all attempts (exit {codes}) - likely withdrawn/restricted/unavailable', 'CHECK availability, then redo once'
        return 'KINGFISHER_GET', 'absent from manifest, no failure recorded in log', 'INVESTIGATE'

    if row['merge'] == 'PARTIAL':
        missing = [r for r in runs if ('KINGFISHER_GET', r) in fails]
        return (f'KINGFISHER_GET ({len(missing) or "?"} of {len(runs)} runs)',
                f'{",".join(missing) or "a run"} download failed; unit merged short',
                'REDO download of missing run(s), then re-merge')

    if ('MERGE_RUNS', unit) in fails:
        return 'MERGE_RUNS', f'merge failed (exit {fails[("MERGE_RUNS", unit)]}) - layout mismatch across runs', 'EXCLUDE (data issue)'

    for proc, col in (('FASTP', 'fastp'), ('SYLPH_PROFILE', 'sylph_profile'),
                      ('TRACS_GATHER', 'tracs_align'), ('TRACS_ALIGN', 'tracs_align')):
        if row.get(col) != 'FAIL':
            continue
        rc = fails.get((proc, unit))
        if rc is None:
            continue
        if rc == 137:
            return proc, 'OOM-killed (exit 137) on final attempt', 'REDO with more memory'
        if rc == KILLED:
            return proc, 'killed externally on final attempt (Slurm/node; no exit status)', 'REDO (likely OOM/node failure - more memory)'
        if is_signal(rc):
            return proc, f'hit walltime/killed (exit {rc}) on final attempt', 'REDO with longer time limit'
        if proc == 'TRACS_GATHER' and reads is not None and reads < GATHER_SHALLOW:
            return proc, f'exit {rc}; gather found no references - {reads} reads after fastp (too shallow)', 'EXCLUDE (data issue)'
        if reads is not None and reads < LOW_READS:
            return proc, f'exit {rc}; {reads} reads after fastp (long-read or ultra-shallow)', 'EXCLUDE (data issue)'
        return proc, f'exit {rc}; {reads if reads is not None else "?"} reads after fastp', 'INVESTIGATE'

    failed = [c for c in ('fastp', 'sylph_profile', 'tracs_align') if row.get(c) == 'FAIL']
    if reads is not None and reads < LOW_READS:
        return '/'.join(failed), f'no failure recorded; {reads} reads after fastp', 'EXCLUDE (data issue)'
    return '/'.join(failed), 'no failure recorded in log', 'INVESTIGATE'


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    results, prefix, logs = sys.argv[1], sys.argv[2], sys.argv[3:]
    log_fails = parse_logs(logs)

    failed, passed = {}, set()  # unit -> list of rows (one per batch that tried it)
    for units_path in sorted(glob.glob(os.path.join(results, 'metadata', 'units.batch*.tsv'))):
        batch = re.search(r'(batch\d+)', units_path).group(1)
        manifest_path = os.path.join(results, f'sample_manifest.{batch}.tsv')
        if not os.path.exists(manifest_path):
            print(f'{batch}: no manifest yet, skipping', file=sys.stderr)
            continue
        if batch not in log_fails:
            print(f'{batch}: not found in the given logs - reasons will be missing', file=sys.stderr)

        unit_runs = {}
        for r in read_tsv(units_path):
            unit_runs.setdefault(r['unit_id'], []).append(r['run'])
        manifest = {r['sample_id']: r for r in read_tsv(manifest_path)}
        fails = log_fails.get(batch, {})

        for unit in sorted(unit_runs):
            row = manifest.get(unit)
            if row and row['merge'] != 'PARTIAL' and all(
                    v == 'PASS' for k, v in row.items() if k not in ('sample_id', 'runs', 'merge')):
                passed.add(unit)
                continue
            runs = unit_runs[unit]
            reads = fastp_reads(results, unit) if row else None
            step, reason, action = classify(unit, row, fails, runs, reads)
            status = 'ABSENT' if row is None else '/'.join(
                [row['merge']] + [v for k, v in row.items() if k not in ('sample_id', 'runs', 'merge')])
            failed.setdefault(unit, []).append([batch, unit, len(runs), ','.join(runs), step, status,
                                                '' if reads is None else reads, reason, action])

    # a unit re-queued in a later batch (e.g. a batch of earlier failures) is reported once:
    # dropped if any attempt passed, otherwise its latest attempt, noting the earlier ones
    out_rows, retry_runs, n_recovered = [], [], 0
    for unit, attempts in failed.items():
        if unit in passed:
            n_recovered += 1
            continue
        row = attempts[-1]
        row.append(','.join(a[0] for a in attempts[:-1]))
        out_rows.append(row)
        if row[8].startswith(('REDO', 'CHECK')):
            retry_runs.extend(row[3].split(','))
    out_rows.sort(key=lambda r: (r[0], r[1]))
    if n_recovered:
        print(f'{n_recovered} unit(s) failed in one batch but passed in another - not reported')

    with open(f'{prefix}.tsv', 'w') as f:
        f.write('\t'.join(['batch', 'unit_id', 'n_runs', 'runs', 'failed_step', 'final_status',
                           'reads_after_fastp', 'reason', 'action', 'earlier_failed_batches']) + '\n')
        for r in out_rows:
            f.write('\t'.join(map(str, r)) + '\n')
    with open(f'{prefix}.retry_runs.txt', 'w') as f:
        f.write(''.join(r + '\n' for r in retry_runs))

    counts = {}
    for r in out_rows:
        counts[r[8]] = counts.get(r[8], 0) + 1
    print(f'{len(out_rows)} failed units -> {prefix}.tsv; {len(retry_runs)} runs to retry -> {prefix}.retry_runs.txt')
    for a, n in sorted(counts.items(), key=lambda x: -x[1]):
        print(f'  {n:5d}  {a}')


if __name__ == '__main__':
    main()
