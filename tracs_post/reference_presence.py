#!/usr/bin/env python3
"""Which references TRACS align found in which samples: a references x samples table.

`tracs distance` only reports a reference when two samples share it, and only pairs under its SNP
cap (-D), so the distance tables can't say where a reference was found. This reads it straight from
the align output in the .sqfs images instead:

  consensus             the sample has a consensus fasta for the reference
                        (<unit>_posterior_counts_ref_<ref>.fasta, header ><unit>_<ref>); this is
                        what `tracs distance` compares
  aligned_no_consensus  reads were mapped (a pileup exists) but TRACS wrote no consensus

Nothing is extracted from the images: the file lists come from the cached listings
(results/tracs_distance/.sqfs_listing/) and the coverage columns from the base composition tables
(results/tracs_distance/.base_composition/, which base_composition.py made by reading every fasta).

Run from QC_pipeline/:
  python3 tracs_post/reference_presence.py [--run-dir results/tracs_distance/run-YYYY-MM-DD]

Output (default results/tracs_distance/reference_presence/):
  presence_long.tsv.gz    one row per (sample, reference): status, length, frac_N, frac_X, frac_called
  presence_matrix.tsv.gz  references (rows) x samples (columns); 1 = consensus present, 0 = not
  frac_called_matrix.tsv.gz  same shape; the called share (ACGT) of the consensus, blank = no consensus.
                          Many consensus fastas are all N/X (frac_called 0), so filter on this.
  usable_matrix.tsv.gz    same, but 1 only where frac_called >= --min-called (the cut the distance/mxsure
                          steps use), and only references usable in at least one sample
  reference_summary.tsv   per reference: species, samples (and individuals) with a consensus
  sample_summary.tsv      per sample: source, image, individual, number of references
  missing_units.tsv       units in the units files that are in no image (failed, dropped or lost)
With --run-dir, individuals come from that run's sample_individual.tsv.
"""
import argparse
import csv
import gzip
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sources as S

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--sources", default="tracs_post/sources.tsv")
ap.add_argument("--run-dir", help="run folder, for individuals (and its sources.tsv)")
ap.add_argument("--out-dir", default="results/tracs_distance/reference_presence")
ap.add_argument("--min-called", type=float,
                help="called share a consensus needs to count as usable (default: the run's min_called, else 0.5)")
args = ap.parse_args()
if args.min_called is None:
    cfg = S.read_config(args.run_dir) if args.run_dir else {}
    args.min_called = float(cfg.get("min_called") or 0) or 0.5

srcs = S.run_sources(args.run_dir) if args.run_dir else S.read_sources(args.sources)
runs_of, unit_src = S.unit_runs(srcs)

individual = {}
if args.run_dir:
    with open(os.path.join(args.run_dir, "sample_individual.tsv")) as fh:
        run_ind = {r["run"]: r["individual"] for r in csv.DictReader(fh, delimiter="\t")}
    for u, rs in runs_of.items():
        inds = {run_ind[r] for r in rs if r in run_ind}
        if len(inds) == 1:
            individual[u] = inds.pop()

# --- read every image ---------------------------------------------------------------------
unit_img, unit_source = {}, {}          # image column: the first image a unit is in
dup_units = defaultdict(list)
rows = {}                               # (unit, ref) -> [status, length, frac_N, frac_X, frac_called]
names, no_comp = {}, []
for s in srcs:
    imgs = S.images(s)
    if not imgs:
        print(f"WARNING: source {s['name']}: no image matches {s['squash']}", file=sys.stderr)
    for img in imgs:
        key = S.cache_key(img)
        mine = set()
        for u in S.list_units(img):
            if u in unit_img:
                dup_units[u].append(key)
            else:
                unit_img[u], unit_source[u] = key, s["name"]
                mine.add(u)
        comp = {}
        cpath = os.path.join(S.COMP_DIR, key + ".tsv")
        if os.path.exists(cpath):
            with open(cpath) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    comp[(r["unit"], r["reference"])] = [r["length"], r["frac_N"], r["frac_X"], r["frac_called"]]
        else:
            no_comp.append(key)
        # a unit in two images keeps, per reference, its best copy (the two can differ)
        for u, ref in S.list_pileups(img):
            rows.setdefault((u, ref), ["aligned_no_consensus", "", "", "", ""])
        for u, ref in S.list_fastas(img):
            new = ["consensus"] + comp.get((u, ref), ["", "", "", ""])
            old = rows.get((u, ref))
            if old is None or old[0] != "consensus" or float(new[4] or -1) > float(old[4] or -1):
                rows[(u, ref)] = new
        for acc, name in S.ref_names(img).items():
            names.setdefault(acc, name)

units = sorted(unit_img)
missing = sorted(set(runs_of) - set(unit_img))
os.makedirs(args.out_dir, exist_ok=True)
out = lambda f: os.path.join(args.out_dir, f)

# --- long table ---------------------------------------------------------------------------
by_ref, by_unit = defaultdict(dict), defaultdict(lambda: [0, 0, 0])
with gzip.open(out("presence_long.tsv.gz"), "wt") as fh:
    fh.write("unit\tindividual\tsource\timage\treference\tstatus\tlength\tfrac_N\tfrac_X\tfrac_called\n")
    for (u, ref) in sorted(rows):
        r = rows[(u, ref)]
        fh.write("\t".join([u, individual.get(u, "NA"), unit_source[u], unit_img[u], ref] + r) + "\n")
        by_ref[ref][u] = r
        called = r[0] == "consensus" and r[4] != "" and float(r[4]) >= args.min_called
        c = by_unit[u]
        c[0] += r[0] == "consensus"; c[1] += called; c[2] += r[0] != "consensus"

# --- references x samples -----------------------------------------------------------------
refs = sorted(by_ref)
usable = lambda r: r[0] == "consensus" and r[4] != "" and float(r[4]) >= args.min_called
n_usable_refs = 0
with gzip.open(out("presence_matrix.tsv.gz"), "wt", compresslevel=4) as pm, \
        gzip.open(out("frac_called_matrix.tsv.gz"), "wt", compresslevel=4) as cm, \
        gzip.open(out("usable_matrix.tsv.gz"), "wt", compresslevel=4) as um:
    for fh in (pm, cm, um):
        fh.write("reference\t" + "\t".join(units) + "\n")
    for ref in refs:
        got = by_ref[ref]
        cons = [u in got and got[u][0] == "consensus" for u in units]
        pm.write(ref + "\t" + "\t".join("1" if c else "0" for c in cons) + "\n")
        cm.write(ref + "\t" + "\t".join(got[u][4] if c else "" for u, c in zip(units, cons)) + "\n")
        use = [c and usable(got[u]) for u, c in zip(units, cons)]
        if any(use):                     # references usable in no sample are left out
            n_usable_refs += 1
            um.write(ref + "\t" + "\t".join("1" if c else "0" for c in use) + "\n")

# --- summaries ----------------------------------------------------------------------------
tag = f"{args.min_called:g}"
with open(out("reference_summary.tsv"), "w") as fh:
    fh.write("\t".join(["reference", "species", "n_samples_consensus", f"n_samples_called_{tag}",
                        "n_samples_aligned_no_consensus", "n_individuals_consensus",
                        f"n_individuals_called_{tag}", "median_frac_called"]) + "\n")
    for ref in refs:
        cons = {u: r for u, r in by_ref[ref].items() if r[0] == "consensus"}
        fc = [float(r[4]) for r in cons.values() if r[4] != ""]
        good = [u for u, r in cons.items() if r[4] != "" and float(r[4]) >= args.min_called]
        ni = len({individual[u] for u in cons if u in individual}) if individual else "NA"
        ng = len({individual[u] for u in good if u in individual}) if individual else "NA"
        fh.write("\t".join(map(str, [ref, names.get(ref, "NA"), len(cons), len(good),
                                     len(by_ref[ref]) - len(cons), ni, ng,
                                     f"{statistics.median(fc):.4f}" if fc else "NA"])) + "\n")

with open(out("sample_summary.tsv"), "w") as fh:
    fh.write("\t".join(["unit", "individual", "source", "image", "n_references_consensus",
                        f"n_references_called_{tag}", "n_references_aligned_no_consensus"]) + "\n")
    for u in units:
        fh.write("\t".join(map(str, [u, individual.get(u, "NA"), unit_source[u], unit_img[u]] + by_unit[u])) + "\n")

with open(out("missing_units.tsv"), "w") as fh:
    fh.write("unit\tsource\truns\n")
    for u in missing:
        fh.write(f"{u}\t{unit_src[u]}\t{','.join(sorted(runs_of[u]))}\n")

n_cons = sum(r[0] == "consensus" for r in rows.values())
print(f"{len(units)} samples in {len(set(unit_img.values()))} images, {len(refs)} references")
print(f"{n_cons} sample-reference consensus fastas, {len(rows) - n_cons} aligned without a consensus")
print(f"usable (frac_called >= {args.min_called:g}): {sum(usable(r) for r in rows.values())} "
      f"sample-reference pairs, {n_usable_refs} references")
print(f"{len(missing)} units from the units files are in no image -> {out('missing_units.tsv')}")
if dup_units:
    print(f"{len(dup_units)} units are in more than one image; the best copy per reference was used")
if no_comp:
    print(f"WARNING: no base composition table for {', '.join(no_comp)}: coverage columns are empty "
          "for them (run tracs_post/base_composition.py build/combine)")
n_nocomp = sum(r[0] == "consensus" and r[4] == "" for r in rows.values())
if n_nocomp and not no_comp:
    print(f"WARNING: {n_nocomp} consensus fastas have no base composition row")
print(f"wrote {args.out_dir}/")
