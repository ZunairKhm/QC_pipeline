#!/usr/bin/env python3
"""Expand a mixed accession list (samples and/or runs) into ENA run accessions.

make_batches.py and main.nf (kingfisher annotate / get -r) only accept run accessions.
Sample accessions (SAMN/SAMEA/SAMD, SRS/ERS/DRS) and experiment accessions (SRX/ERX/DRX)
are expanded to all their runs; run
accessions (SRR/ERR/DRR) are kept as is. ENA rejects a whole request if it mixes accession
types or contains one invalid accession, so accessions are queried per type in chunks, and
invalid ones are dropped, retried without, and reported.

usage: resolve_accessions.py ACCESSIONS.txt RUNS_OUT.txt [--unresolved UNRESOLVED_OUT.tsv]
"""
import argparse
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

ENA = "https://www.ebi.ac.uk/ena/portal/api/search"
CHUNK = 500

ap = argparse.ArgumentParser()
ap.add_argument("accessions")
ap.add_argument("runs_out")
ap.add_argument("--unresolved", help="default: RUNS_OUT with a .unresolved.tsv suffix")
args = ap.parse_args()
unresolved_out = args.unresolved or re.sub(r"\.txt$", "", args.runs_out) + ".unresolved.tsv"

inputs = list(dict.fromkeys(l.strip() for l in open(args.accessions) if l.strip()))


def kind(acc):
    if re.match(r"^SAM[NED][A-Z]?\d+$", acc):
        return "biosample"
    if re.match(r"^[SED]RS\d+$", acc):
        return "sra_sample"
    if re.match(r"^[SED]RX\d+$", acc):
        return "experiment"
    if re.match(r"^[SED]RR\d+$", acc):
        return "run"
    return None


def query(accs):
    """Return (invalid_accession, None) if ENA rejects one, else (None, rows)."""
    body = urllib.parse.urlencode({
        "result": "read_run",
        "includeAccessions": ",".join(accs),
        "fields": "run_accession,sample_accession,secondary_sample_accession,experiment_accession",
        "format": "tsv",
        "limit": 0,
    }).encode()
    err = ""
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(ENA, data=body), timeout=300) as r:
                return None, r.read().decode().splitlines()[1:]
        except urllib.error.HTTPError as e:
            msg = e.read().decode(errors="replace")
            m = re.search(r"Invalid accession '([^']+)'", msg)
            if m:
                return m.group(1), None
            err = f"HTTP {e.code}: {msg[:200]}"
        except (urllib.error.URLError, TimeoutError) as e:
            err = str(e)
        time.sleep(10 * (attempt + 1))
    sys.exit(f"ENA query failed after retries: {err}")


groups = {}
unresolved = []  # (accession, reason)
for acc in inputs:
    k = kind(acc)
    if k is None:
        unresolved.append((acc, "unrecognised_format"))
    else:
        groups.setdefault(k, []).append(acc)

runs = {}  # run -> input accession it came from (insertion ordered)
for k, accs in groups.items():
    for i in range(0, len(accs), CHUNK):
        chunk = accs[i:i + CHUNK]
        while chunk:
            bad, rows = query(chunk)
            if bad:
                unresolved.append((bad, "invalid_on_ena"))
                if bad not in chunk:  # should not happen; avoid an endless loop
                    sys.exit(f"ENA rejected {bad}, which is not in the query")
                chunk = [a for a in chunk if a != bad]
                continue
            wanted = set(chunk)
            matched = set()
            for row in rows:
                run, sample, sec, exp = (row.split("\t") + ["", "", ""])[:4]
                src = next((a for a in (run, sample, sec, exp) if a in wanted), run)
                matched.add(src)
                runs.setdefault(run, src)
            unresolved += [(a, "no_runs_on_ena") for a in chunk if a not in matched]
            break
        print(f"{k}: {min(i + CHUNK, len(accs))}/{len(accs)} queried, {len(runs)} runs so far",
              file=sys.stderr)

with open(args.runs_out, "w") as f:
    f.write("\n".join(runs) + "\n")
with open(unresolved_out, "w") as f:
    f.write("accession\treason\n")
    f.writelines(f"{a}\t{r}\n" for a, r in unresolved)

print(f"{len(inputs)} input accessions -> {len(runs)} runs ({args.runs_out})")
print(f"{len(unresolved)} unresolved ({unresolved_out})")
