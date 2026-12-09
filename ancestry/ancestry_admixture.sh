#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Supervised ADMIXTURE ancestry inference from the joint exome VCF.
#
# Inputs : joint_germline VCF from nf-core/sarek (GRCh38, chr-prefixed)
#          1000 Genomes 30x GRCh38 reference panel (NYGC; Byrska-Bishop 2022),
#          as distributed on the PLINK 2 resources page
# Outputs: merged.pruned.<K>.Q  ancestry proportions, one row per sample
#          merged.pruned.<K>.P  allele frequencies per ancestral population
#
# Settings are those used for the manuscript; see README.md.
# ---------------------------------------------------------------------------
set -euo pipefail

VCF=${1:?usage: ancestry_admixture.sh <joint.vcf.gz> <1kg_prefix> <outdir>}
KG=${2:?}            # PLINK prefix of the 1000 Genomes 30x GRCh38 panel
OUT=${3:?}

K=4                  # AFR, EUR, EAS, SAS
PRUNE_WINDOW=50
PRUNE_STEP=5
PRUNE_R2=0.2
THREADS=8

mkdir -p "$OUT"
cd "$OUT"

# 1. Biallelic autosomal SNPs only, with a call in every sample.
bcftools view -m2 -M2 -v snps -r chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,\
chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22 \
    -i 'F_MISSING==0' -Oz -o cohort.snps.vcf.gz "$VCF"
bcftools index -t cohort.snps.vcf.gz

# 2. Intersect with the reference panel so both sets carry the same sites.
#    The panel is restricted beforehand to the populations listed in README.md;
#    AMR, ASW, ACB and FIN are excluded.
plink --vcf cohort.snps.vcf.gz --make-bed --double-id --out cohort
plink --bfile cohort --bmerge "$KG" --make-bed --out merged

# 3. LD-prune. ADMIXTURE assumes unlinked markers.
plink --bfile merged --indep-pairwise "$PRUNE_WINDOW" "$PRUNE_STEP" "$PRUNE_R2" --out prune
plink --bfile merged --extract prune.prune.in --make-bed --out merged.pruned

# 4. Supervised run. merged.pruned.pop carries the superpopulation label for
#    each reference sample and a blank line for each cohort sample; its row
#    order must match merged.pruned.fam exactly.
admixture --supervised -j${THREADS} merged.pruned.bed "$K"

echo "ancestry proportions: merged.pruned.${K}.Q (row order = merged.pruned.fam)"

# Contamination and heterozygosity were estimated separately with somalier
# v0.3.5 (CHARR) and used to flag unreliable ancestry estimates; see README.md.
