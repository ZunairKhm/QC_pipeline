#!/bin/bash --login
# Head job for the PHLAME E. coli test: samples picked from the existing sylph profiles for
# carrying E. coli at depth (MehtaRS_2018). SRR6028636 / SRR6028637 / SRR6028275 = one person
# at day 0, 2 and 180 (E. coli 58-82x); SRR6054563 = another person (28x). PHLAME only.
# Submit from QC_pipeline/:  sbatch tests/strain_alt/sbatch_phlame_ecoli.sh
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --job-name="phlame-ecoli-test-head"
#SBATCH --account=pawsey1172
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --time=12:00:00
#SBATCH --output=tests/strain_alt/head-ecoli-%j.out

module load pawseyenv/2025.08
module load gcc-native/14.2 nextflow/25.04.6 singularity/4.1.0-slurm
export SINGULARITY_CACHEDIR=/scratch/pawsey1172/zkhurram/.singularity_cache
export NXF_SINGULARITY_CACHEDIR=/scratch/pawsey1172/zkhurram/.singularity_cache
export NXF_HOME=~/scratch_directory/.nextflow
export SINGULARITY_TMPDIR=/tmp
unset SBATCH_EXPORT

nextflow run main.nf -profile setonix --filter_method nohuman \
    --kingfisher tests/strain_alt/accessions_ecoli.txt \
    --outdir "$PWD/results/phlame_ecoli_test" \
    --runphlame --phlame_dbs ../databases/phlame/phlame_dbs.tsv \
    -with-trace tests/strain_alt/trace_ecoli.txt \
    -with-report tests/strain_alt/report_ecoli.html \
    -resume ${NXF_EXTRA:-}
