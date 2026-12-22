# PHLAME plus the tools it shells out to. The biocontainers phlame image ships phlame alone
# (no samtools / bcftools / bowtie2), but `phlame classify` runs `samtools mpileup` itself and
# the reads have to be aligned with bowtie2 first.
# Build for Setonix:  docker buildx build --platform linux/amd64 -t zunairkhm/phlame:v1.0 .
FROM mambaorg/micromamba:1.5.8
RUN micromamba install -y -n base -c conda-forge -c bioconda \
        python=3.12 numpy=1.26.4 phlame=1.1.0 samtools=1.21 bcftools=1.21 bowtie2=2.5.4 raxml=8.2.13 procps-ng \
    && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH
