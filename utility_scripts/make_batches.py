#!/usr/bin/env python3
"""Split a run-accession list into batches that fit on scratch.

Each batch's work dir holds roughly 3x its raw download (download + merged copy + fastp
output) until the batch ends, so batches are capped by raw ENA fastq_bytes. Runs are grouped
by sample_accession - the same grouping main.nf merges on - so a sample is never split across
batches (that would merge it from too few runs).

Input must be run accessions; expand sample accessions first with resolve_accessions.py.

usage: make_batches.py ACCESSIONS.txt OUTDIR [--budget-gb 200] [--start-index N]
writes OUTDIR/batchNN.txt (one run per line) and OUTDIR/batches.tsv (summary)

Re-batching while a dataset is part-way through (e.g. after a scratch quota change): pass the
same full run list with --start-index N. batch00..batch(N-1) are kept untouched and their runs
excluded; the remaining runs are re-split into batchNN onwards, old batchNN+ files are replaced,
and batches.tsv keeps its rows for the kept batches. Choose N past every batch that is DONE or
currently running (run_batches.sbatch reads each batch file only when it reaches it).
--rerun FILE lists runs to batch again even though a kept batch already has them (e.g. failed
downloads); list every run of a multi-run sample, since samples are merged within a batch.

--sort-by-size packs samples smallest to largest instead of in input order, so each batch holds
samples of similar size: per-task runtimes within a batch are then alike (less waiting on one
huge sample at the end of a batch), and the few very large samples share their own batches.
"""
import argparse
import glob
import os
import re
import sys
import urllib.parse
import urllib.request
from collections import OrderedDict

ENA = "https://www.ebi.ac.uk/ena/portal/api/search"

ap = argparse.ArgumentParser()
ap.add_argument("accessions")
ap.add_argument("outdir")
ap.add_argument("--budget-gb", type=float, default=200)
ap.add_argument("--start-index", type=int, default=0,
                help="keep batch00..batch(N-1) in OUTDIR and re-batch the remaining runs from N")
ap.add_argument("--rerun", help="file of runs to batch again even if a kept batch has them")
ap.add_argument("--sort-by-size", action="store_true",
                help="pack samples smallest to largest so batches hold similarly sized samples")
ap.add_argument("--max-runs", type=int, default=0,
                help="also close a batch at this many runs (0 = no cap); with --sort-by-size the "
                     "small-sample batches would otherwise hold thousands of runs")
args = ap.parse_args()
rerun = set(l.strip() for l in open(args.rerun) if l.strip()) if args.rerun else set()

runs = list(dict.fromkeys(l.strip() for l in open(args.accessions) if l.strip()))

# --- batches kept from an earlier split ------------------------------------------------------
kept_rows = []
if args.start_index > 0:
    kept_runs = set()
    for i in range(args.start_index):
        path = os.path.join(args.outdir, f"batch{i:02d}.txt")
        if not os.path.exists(path):
            sys.exit(f"--start-index {args.start_index}: {path} does not exist")
        kept_runs.update(l.strip() for l in open(path) if l.strip())
    kept_runs -= rerun
    with open(os.path.join(args.outdir, "batches.tsv")) as f:
        for line in f.read().splitlines()[1:]:
            m = re.match(r"batch(\d+)\t", line)
            if m and int(m.group(1)) < args.start_index:
                kept_rows.append(line)
    before = len(runs)
    runs = [r for r in runs if r not in kept_runs]
    print(f"keeping batch00-batch{args.start_index - 1:02d} ({before - len(runs)} runs); "
          f"re-batching {len(runs)} remaining runs from batch{args.start_index:02d}")
    if not runs:
        sys.exit("nothing left to re-batch")

# --- sizes from ENA --------------------------------------------------------------------------
body = urllib.parse.urlencode({
    "result": "read_run",
    "includeAccessions": ",".join(runs),
    "fields": "run_accession,sample_accession,fastq_bytes",
    "format": "tsv",
    "limit": 0,
}).encode()
with urllib.request.urlopen(urllib.request.Request(ENA, data=body), timeout=300) as r:
    rows = r.read().decode().splitlines()[1:]

samples = OrderedDict()  # sample_accession -> [runs], [bytes]
found = set()
for row in rows:
    run, sample, fq_bytes = (row.split("\t") + ["", ""])[:3]
    size = sum(int(b) for b in fq_bytes.split(";") if b)
    s = samples.setdefault(sample or run, [[], 0])
    s[0].append(run)
    s[1] += size
    found.add(run)

missing = [r for r in runs if r not in found]
if missing:
    # still run them - the pipeline records them as download failures - in their own batch
    print(f"warning: {len(missing)} accession(s) not found on ENA: {', '.join(missing[:10])}...")

budget = args.budget_gb * 1e9
order = list(samples.items())
if args.sort_by_size:
    order.sort(key=lambda kv: kv[1][1])
batches, cur, cur_bytes = [], [], 0
spans, cur_sizes = [], []  # per batch: (smallest, largest) sample, for the printout
for sample, (sruns, size) in order:
    if cur and (cur_bytes + size > budget
                or (args.max_runs and len(cur) + len(sruns) > args.max_runs)):
        batches.append((cur, cur_bytes))
        spans.append((min(cur_sizes), max(cur_sizes)))
        cur, cur_bytes, cur_sizes = [], 0, []
    cur += sruns
    cur_bytes += size
    cur_sizes.append(size)
if cur:
    batches.append((cur, cur_bytes))
    spans.append((min(cur_sizes), max(cur_sizes)))
if missing:
    batches.append((missing, 0))
    spans.append((0, 0))

# --- write -----------------------------------------------------------------------------------
os.makedirs(args.outdir, exist_ok=True)
# drop superseded batch files so run_batches.sbatch's batch count matches the new split
for path in glob.glob(os.path.join(args.outdir, "batch*.txt")):
    m = re.fullmatch(r"batch(\d+)\.txt", os.path.basename(path))
    if m and int(m.group(1)) >= args.start_index:
        os.remove(path)

with open(os.path.join(args.outdir, "batches.tsv"), "w") as summary:
    summary.write("batch\truns\traw_gb\n")
    for line in kept_rows:
        summary.write(line + "\n")
    for i, ((bruns, size), (lo, hi)) in enumerate(zip(batches, spans), start=args.start_index):
        name = f"batch{i:02d}"
        with open(os.path.join(args.outdir, f"{name}.txt"), "w") as f:
            f.write("\n".join(bruns) + "\n")
        summary.write(f"{name}\t{len(bruns)}\t{size / 1e9:.1f}\n")
        print(f"{name}\t{len(bruns)} runs\t{size / 1e9:.1f} GB raw\t"
              f"samples {lo / 1e9:.2f}-{hi / 1e9:.2f} GB")
