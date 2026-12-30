#!/usr/bin/env bash
# Export ORT_REF_DIR to a local folder with these input subdirectories.
: "${ORT_REF_DIR:?Set ORT_REF_DIR before running imputation}"
export HS37D5_FASTA="$ORT_REF_DIR/hs37d5.fa"
export PHASE3_REF_PATTERN="$ORT_REF_DIR/1000G_phase3_b37/ALL.chr{CHROM}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
export PHASE3_SITES_TSV_PATTERN="$ORT_REF_DIR/1000G_sites_hg19/1000GP.chr{CHROM}.sites.tsv.gz"
export GENETIC_MAP_PATTERN="$ORT_REF_DIR/maps/chr{CHROM}.b37.gmap.gz"
export BCFTOOLS=bcftools TABIX=tabix THREADS=0
export GLIMPSE1_CHUNK=GLIMPSE_chunk GLIMPSE1_PHASE=GLIMPSE_phase
export GLIMPSE1_LIGATE=GLIMPSE_ligate GLIMPSE1_SAMPLE=GLIMPSE_sample
