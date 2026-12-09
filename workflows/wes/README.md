# Whole-exome sequencing workflow

## Library preparation and sequencing

Libraries were prepared from 100-200 ng DNA with the NEBNext Ultra II FS DNA
Library Prep Kit for Illumina (New England Biolabs), quantified with the Qubit
dsDNA High Sensitivity Assay (Thermo Fisher Scientific) and checked on a
TapeStation (Agilent). Pools were captured with the SeqCap EZ Exome v3 panel
(Roche NimbleGen, 64 Mb) and sequenced on an Illumina NovaSeq S4, paired-end
150 bp.

Median coverage across the exome target was 175.7x; 95.0% of targeted loci were
covered at 50x and 79.2% at 100x.

## Pipeline

nf-core/sarek v3.8.1 (Nextflow v25.10.4).

| Step | Tool and version |
|---|---|
| Host/graft separation (PDX only) | xengsort (human GRCh38 vs mouse GRCm39, both Ensembl release 104) |
| Alignment | BWA-MEM2 |
| Duplicate marking and recalibration | GATK (known sites: dbSNP build 138; Mills and 1000 Genomes gold standard indels) |
| Variant calling | GATK HaplotypeCaller v4.6.1.0 |
| Annotation and assembly | Golden Helix VarSeq v3.0.1 |

Analysis was restricted to the SeqCap EZ Exome v3 capture intervals, lifted over
from hg19 to GRCh38 with UCSC liftOver. The lifted file is deposited here as
`SeqCap_EZ_Exome_v3_capture.GRCh38.bed.gz` (367,731 intervals, 64.18 Mb); see
`capture_bed_liftover.md`.

Variants are **tumor-only calls**; germline and somatic variants were not
distinguished, as no matched normal samples were sequenced.

## Annotation sources

RefSeq Genes 110 v2; dbNSFP v4.5c; ClinVar (2026-09-03); CADD v1.7;
1000 Genomes Phase 3 v5a; gnomAD exomes v4.1. Aggregated dbNSFP prediction
scores were generated with an internal aggregation tool.

## Filters

1. Remove variants that did not pass the pipeline filter (FILTER=PASS), via the
   VarSeq filter chain.
2. GATK hard filters, retaining variants with quality by depth (QD) > 0.4, read
   position rank sum between -6 and 6, mapping quality (MQ) > 40, mapping
   quality rank sum between -12 and 12, and Fisher strand bias (FS) < 60, or
   with the annotation missing.
3. Remove variants with fewer than three reads supporting the alternate allele,
   or an alternate allele frequency below 0.01.
4. Restrict the final multi-sample VCF to non-synonymous variants
   (loss-of-function, missense and unknown effect).

## Sample identity

Three exomes in this cohort failed sample-identity QC and no DNA result is
reported in the manuscript. Read `../../docs/exome_identity_qc.md` before
reusing these data.

## Genetic ancestry

Ancestry was inferred from these exomes with supervised ADMIXTURE against
1000 Genomes reference populations; the procedure is in `../../ancestry/`.

## Files in this folder

| File | Contents |
|---|---|
| `sarek_params.yaml` | The parameter file passed to the pipeline, as run |
| `sarek.samplesheet.csv` | The 35 samples, with the 8 PDX rows pointing at graft FASTQ files |
| `SeqCap_EZ_Exome_v3_capture.GRCh38.bed.gz` | Capture intervals, lifted to GRCh38 |
| `capture_bed_liftover.md` | How the BED was lifted, and the checks on the result |
| `run_sarek.sh` | The command used |

Deviations from pipeline defaults (`skip_tools: vcftools`) and the reason the
pipeline's own VEP/snpEff annotations were not used are in
`../../docs/deviations.md`. Host/graft separation is documented in
`../xengsort/`. Model names are mapped in `../sample_specimen_mapping.csv`.

The VarSeq filter chain was applied interactively in Golden Helix VarSeq v3.0.1
and is described step by step above rather than deposited as a file.
The institutional `nextflow.config` (Great Lakes HPC queue, account and resource
settings) is not deposited: it controls scheduling only and does not affect
results.
