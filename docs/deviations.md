# Deviations from pipeline defaults

Both sequencing pipelines were run with nf-core defaults except as listed here.
Each deviation affects a QC step only; no counts, alignments or variant calls
depend on them.

## nf-core/rnaseq

| Parameter | Value | Reason |
|---|---|---|
| `skip_dupradar` | `true` | dupRadar hung indefinitely at 0% CPU on the two largest BAMs (`CAL1483Dp2612-26-18`, 24.6 GB; `HCC21573D`, 11.2 GB) on both the original nodes and on retry. It produces one duplication-versus-expression plot; Picard MarkDuplicates still reports duplicate rates. |

## nf-core/sarek

| Parameter | Value | Reason |
|---|---|---|
| `skip_tools` | `vcftools` | `vcftools --TsTv-by-count` aborted with a core dump on the 35-sample, 219,608-variant joint VCF, a known weakness on large multi-sample files. Because it sits upstream of annotation in the workflow graph, its crash blocked VEP, snpEff and MultiQC. `bcftools stats` still reports Ts/Tv. |

## Annotation actually used

sarek was run with `tools: haplotypecaller,vep,snpeff`, so the pipeline emits
VEP- and snpEff-annotated VCFs. **Those annotations were not used.** The variant
annotations in the manuscript and its supplementary tables come from Golden
Helix VarSeq v3.0.1 (RefSeq Genes 110 v2, dbNSFP v4.5c, ClinVar 2026-09-03,
CADD v1.7, 1000 Genomes Phase 3 v5a, gnomAD exomes v4.1), applied to the joint
VCF. The sarek VEP cache (release 115) and snpEff database (GRCh38.99) are
recorded in `sarek_params.yaml` for completeness only.

## Reference builds

The two pipelines use the same genome build with different contig naming:

- RNA-seq: Ensembl GRCh38 release 113 (unprefixed contigs, `1`, `2`, ...)
- WES: GATK GRCh38 bundle (`chr`-prefixed contigs)

The capture interval BED was lifted to `chr`-prefixed GRCh38 to match the WES
reference. Expression values in the original submission were generated against
hg19/GRCh37.87 and are not directly comparable to the GRCh38 values here.
