#!/bin/bash --login
# Head job for the StrainPhlAn / PHLAME test: four HansenLBS_2018 samples that already have
# TRACS results (SRR7989937 + SRR7989938 = one person 56 days apart; SRR7989831 and
# SRR7989905 = two other people). Submit from QC_pipeline/ (the database paths in
# nextflow.config are relative to the launch directory):
#   sbatch tests/strain_alt/sbatch_strain_alt.sh
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --job-name="strain-alt-test-head"
#SBATCH --account=pawsey1172
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --time=12:00:00
#SBATCH --output=tests/strain_alt/head-%j.out

module load pawseyenv/2025.08
module load gcc-native/14.2 nextflow/25.04.6 singularity/4.1.0-slurm
export SINGULARITY_CACHEDIR=/scratch/pawsey1172/zkhurram/.singularity_cache
export NXF_SINGULARITY_CACHEDIR=/scratch/pawsey1172/zkhurram/.singularity_cache
export NXF_HOME=~/scratch_directory/.nextflow
export SINGULARITY_TMPDIR=/tmp
unset SBATCH_EXPORT

nextflow run main.nf -profile setonix --filter_method nohuman \
    --kingfisher tests/strain_alt/accessions.txt \
    --outdir "$PWD/results/strain_alt_test" \
    --runstrainphlan \
    --runphlame --phlame_dbs ../databases/phlame/phlame_dbs.tsv \
    -with-trace tests/strain_alt/trace.txt \
    -with-report tests/strain_alt/report.html \
    -resume ${NXF_EXTRA:-}
