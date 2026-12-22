#!/bin/bash --login
# StrainPhlAn + PHLAME (E. coli) on the Yaffe cohort, as the comparison to the TRACS workflow.
# Submit from QC_pipeline/ (database paths in nextflow.config are relative to the launch dir):
#   sbatch --export=ALL,ACC=<accession file>,LABEL=<run label> tests/yaffe_strain_alt/sbatch_yaffe_strain_alt.sh
# Resumes the most recent session by default. Add RESUME= (empty) to start a fresh session,
# which is needed while another run launched from this folder is still going (its session
# is locked), or RESUME='-resume <session id>' to pick a specific one.
# Every label shares results/yaffe_strain_alt and the work dir, so a later label resumes
# whatever an earlier one already finished for the same accessions.
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --job-name="yaffe-strain-alt-head"
#SBATCH --account=pawsey1172
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --time=24:00:00
#SBATCH --output=tests/yaffe_strain_alt/head-%j.out

: "${ACC:?set ACC to the accession file}" "${LABEL:?set LABEL to the run label}"

module load pawseyenv/2025.08
module load gcc-native/14.2 nextflow/25.04.6 singularity/4.1.0-slurm
export SINGULARITY_CACHEDIR=/scratch/pawsey1172/zkhurram/.singularity_cache
export NXF_SINGULARITY_CACHEDIR=/scratch/pawsey1172/zkhurram/.singularity_cache
export NXF_HOME=~/scratch_directory/.nextflow
export SINGULARITY_TMPDIR=/tmp
unset SBATCH_EXPORT

nextflow run main.nf -profile setonix --filter_method nohuman \
    --kingfisher "$ACC" \
    --outdir "$PWD/results/yaffe_strain_alt" \
    --run_label "$LABEL" \
    --runstrainphlan \
    --runphlame --phlame_dbs ../databases/phlame/phlame_dbs.tsv \
    -with-trace "tests/yaffe_strain_alt/trace.$LABEL.$SLURM_JOB_ID.txt" \
    ${RESUME--resume}
