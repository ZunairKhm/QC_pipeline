# Nextflow pipeline for preprocessing metagenomic reads and running through sylph profile and query. 
Pick the cluster with `-profile`: `conf/setonix.config` (Pawsey, pawsey1172) or `conf/spartan.config`
(UniMelb, punim2582) hold the account, database paths, container engine, modules, work dir, submission
limits and the resource requests that depend on how each cluster grants cores. Everything else (containers,
retry rules, tool settings) is shared in `nextflow.config`. `main.nf` stops if no profile is given.

for spartan
```bash
module load Nextflow/x.x.x
module load GCCcore/x.x.x
module load Apptainer/x.x.x
nextflow run main.nf -profile spartan --kingfisher accessions.txt
```

for pawsey (submit from QC_pipeline/: database paths are relative to the launch dir)
```bash
module load gcc-native/14.2
module load pawseyenv/2025.08
module load nextflow/25.04.6
module load singularity/4.1.0-slurm

nextflow run main.nf -profile setonix --kingfisher accessions.txt  -resume
```

- `--filter_method` defaults to `none`; pass `--filter_method nohuman` (or `deacon`) for host read removal.
- `--kingfisher` needs run accessions; `utility_scripts/resolve_accessions.py` expands sample (SAMN/SAMEA/SRS...)
  and experiment (SRX/ERX/DRX) accessions into runs via ENA.
## Notes:
- Many samples are split across multiple runs (in these accession lists, 10,523 runs = 6,160 samples). You still just pass an accession list; the pipeline runs `kingfisher annotate` first, groups runs by `sample_accession`, and merges each sample's runs into one unit. Single-run units skip the merge.
- A merged unit is named after its first run accession (lowest sorted), so output filenames stay accession-based and the id is stable across `-resume`. `results/metadata/units.tsv` maps each unit to its runs.
- Some samples mix PAIRED and SINGLE runs, which cannot be concatenated into one pair of files. In those samples the single-end runs are dropped and listed in `results/metadata/dropped_runs.tsv`. On these lists that drops 16% of runs but only 1.4% of bytes - though 28 samples lose more than half their data that way.
- Group on `sample_accession`, never the `number_of_runs_for_sample` metadata field - the latter is unreliable (reports 1 for samples that clearly have 8 runs).
- If some runs of a multi-run unit fail to download, the unit still merges from what arrived. `results/merge_logs/*.merge.tsv` records expected vs merged run counts; grep for PARTIAL to find incomplete units.
- `results/metadata/` holds the raw `run_metadata.tsv`, the derived `units.tsv` (unit -> runs) and `dropped_runs.tsv`.
- Nextflow's own options take a SINGLE dash (-resume, -with-report); a double dash makes it a pipeline parameter instead. `--resume` silently does nothing, so every task re-runs - use `-resume`.
- Another HPC needs its own conf/<cluster>.config and an entry in the profiles block of nextflow.config.
- Publish directories need to be modified in each process (main.nf for deacon and kingfisher, and under modules for fastp, sylph profile, sylph query, and kraken). 
- Kraken2 can be run optionally with the flag --runkraken2
- TRACS align (strain-level transmission inference, https://github.com/gtonkinhill/tracs, docs: https://gthlab.au/tracs/#/alignment) can be run optionally with the flag --runtracsalign, aligning to the reference fasta file(s) given by --tracs_refseqs (no sourmash database is used, so alignment is direct to the given reference(s) with no on-the-fly genome downloads).
- deacon can be run instead of nohuman with the flag --filter_method="deacon"
- Unwanted steps can be commented out in the workflow section of main.nf.
- Currently set up to run sylph profile and sylph query with different databases (gtdb 95 and 99) however that can be easily changed.
- Currently set up for SLURM and Singularity (specifically for pawsey) but this can be modified in nextflow.config (look at commented out code). Remember to launch the pipeline with either sbatch or an interactive session (ideally on workflow nodes).
- nf-boost cleanup would've been very useful for deleting intermediate files but it does not consistently work.
- Maybe important to mention that I copied the available sylph-profile nf core module and swapped out "profile" for "query" to make a sylph-query module.
- For every accession specified, the pipeline will duplicate the files downloaded twice so consider not specifying more than ~250GB worth of accessions for each run for every 1TB of space available. 
- Each run writes `results/sample_manifest.tsv`: one row per unit with `runs` (how many runs it was built from) and `merge` (COMPLETE / PARTIAL / single_run), then PASS/FAIL per stage. Failed samples are skipped rather than killing the run, so this is how you spot them. Watch for `PARTIAL` - those units passed their stages but were merged from fewer runs than expected, so they are quietly short on data. When running batches into a shared --outdir, pass --run_label <name> so each batch writes its own `sample_manifest.<name>.tsv` instead of overwriting the previous batch's.
- Some utility scripts are provided: sbatch for running bracken (could be implemented into the pipeline but it took 5 mins to run across 100+ samples so its not too annoying); and some kraken and sylph utility scripts to merge the reports; and convert kraken to mpa format)

## Alternative strain-tracking tools (StrainPhlAn, PHLAME)
Two optional per-sample stages run off the same fastp reads as TRACS, for comparison with it:
- `--runstrainphlan`: MetaPhlAn (keeping the SAM) then `sample2markers.py`. Outputs `results/metaphlan_profile/<id>.metaphlan.tsv` and `results/strainphlan/consensus_markers/<id>.json.bz2`. Needs `--metaphlan_db` (directory) and `--metaphlan_index` (defaults in nextflow.config: `mpa_vJan26_CHOCOPhlAnSGB_202605`, MetaPhlAn 4.3 image). The cohort-level steps (`strainphlan` per SGB, trees, pairwise distances) are not in the pipeline; they run afterwards on the consensus markers, like `tracs distance`.
- `--runphlame --phlame_dbs <tsv>`: for each species in the tsv (header `name<TAB>reference<TAB>classifier`), bowtie2 to that species' reference, duplicate removal, `phlame classify -m bayesian`. Outputs `results/phlame/<species>/<id>.<species>_frequencies.csv` (clade frequencies), `_fitinfo.data` and a flagstat. The reference must be the genome the classifier was built on. PHLAME only publishes classifiers for C. acnes, S. epidermidis and E. coli; any other species needs a database built from a dozen or more isolate genomes (`phlame makedb`). `../databases/phlame/phlame_dbs.tsv` has E. coli (reference K-12 MG1655 NC_000913.3 - inferred from the label `Ecoli_ASM584` in the paper's analysis code, not stated by the authors).
- Test run: `sbatch tests/strain_alt/sbatch_strain_alt.sh` (four HansenLBS_2018 samples into `results/strain_alt_test`).
