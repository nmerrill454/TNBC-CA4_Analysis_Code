# RNA sequencing workflow

Prepared by Gourab Mukherjee, Merajver Lab, University of Michigan (2026-09-22).

## Pipeline

nf-core/rnaseq v3.23.0 (Nextflow v25.10.4), Singularity containers, run on the
University of Michigan Great Lakes HPC cluster. Default nf-core/rnaseq
parameters were used for STAR and RSEM.

| Step | Tool and version |
|---|---|
| Host/graft separation (PDX only) | xengsort 1.5.0.3 |
| Read QC | FastQC 0.12.1, fq 0.12.0 |
| Trimming | Trim Galore! 0.6.10 (wraps cutadapt) |
| Alignment | STAR 2.7.10a |
| Quantification | RSEM 1.3.1 |
| Strandedness inference | Salmon 1.10.3 (inferred per sample, not asserted) |
| Duplicate marking | Picard 3.4.0 |
| QC | samtools 1.22.1, RSeQC 5.0.4, Qualimap 2.3, DESeq2 1.46.0, MultiQC |

## Reference

Ensembl GRCh38 release 113
(`Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa`, `Homo_sapiens.GRCh38.113.gtf`).

## Samples

35 samples: 27 cell lines and 8 PDXs.

For the 8 PDX samples, reads were separated into human (graft) and mouse (host)
fractions with xengsort and only graft-assigned reads were carried forward.
Measured mouse content was 1.00% (range 0.40-1.66%); reads in the ambiguous
"both" class (2.94%, range 1.66-4.70%) were also excluded.

PDX samples: PDX2001075184PEP38-31, PDX2001075248LNP108-8, PDX24009040P3,
PDX24009040P4, PDX3402P308-30, PDX4110P210-17, PDXBC3P29-10,
VARI068HighPassagePDX9-4.

## Outputs deposited

| File | Contents |
|---|---|
| `rsem.merged.gene_counts.tsv` | Raw RSEM expected counts, 78,932 genes x 35 samples |
| `rsem.merged.gene_tpm.tsv` | TPM, normalized for gene length and library depth |
| `multiqc_report.html` | Quality control, all 35 samples |

## Note on the reference build

This analysis used GRCh38 (Ensembl 113). Expression values in the original
submission were generated against hg19/GRCh37.87, so values are not directly
comparable between the two builds.

## Files in this folder

| File | Contents |
|---|---|
| `rnaseq_params.yaml` | The parameter file passed to the pipeline, as run |
| `rnaseq.samplesheet.csv` | The 35 samples, with the 8 PDX rows pointing at graft FASTQ files |
| `run_rnaseq.sh` | The command used |

Deviations from pipeline defaults (`skip_dupradar`) are explained in
`../../docs/deviations.md`. Host/graft separation is documented in
`../xengsort/`. Model names are mapped in `../sample_specimen_mapping.csv`.

The institutional `nextflow.config` (Great Lakes HPC queue, account and resource
settings) is not deposited: it controls scheduling only and does not affect
results.
