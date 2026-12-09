# Exome sample identity QC

Three of the 35 exomes do not carry the genotype of the model they are labelled
with. This is recorded here because the FASTQ files are deposited under those
labels and the configuration in `workflows/wes/` will reproduce the same calls.

## What was found

| Analysis sample | Labelled model | Sequencing library |
|---|---|---|
| `BT5493Dp12` | BT-549 | `Sample_130035` |
| `MDA-MB-2313Dp1612-12-18` | MDA-MB-231 | `Sample_130056` |
| `MDA-MB-4363Dp1312-26-18` | MDA-MB-436 | `Sample_130058` |

The three share 84-92% of their called variants (Jaccard similarity 0.843-0.918,
against a median of 0.364 across all other pairs in the cohort) - the same range
as same-patient replicate pairs in this cohort. All three carry the MDA-MB-231
hallmark genotype (KRAS G13D, BRAF G464V, TP53 R280K). Private variant counts
are 10, 19 and 10, against 60-312 for every other model.

The matching RNA-seq libraries correlate at r = 0.70-0.81, below the replicate
level of 0.89, so the three **cultures** are distinct from one another. The
cell-line authentication record is consistent with this: BT-549, MDA-MB-436 and
HCC70 had previously failed STR profiling with high MDA-MB-231 content, and
MDA-MB-436's own reported hallmarks (FHIT deletion, RB1 frameshift,
TP53 p.Glu204fs) are absent from this exome.

## Interpretation

The pattern - near-identical DNA, clearly different RNA - points to a sample
swap or mislabel at DNA extraction or library preparation for these three
libraries, not to a pipeline artefact, index hopping, or contaminated cultures.

## Consequence for this repository

- No DNA variant result is reported in the manuscript. The correlation analysis
  is reproducible from `R/01_molecular_correlates.R` with `platform <- "DNA"`,
  but its output is not a published finding.
- The three libraries are retained in `workflows/wes/sarek.samplesheet.csv` so
  that the deposited run can be reproduced exactly. Anyone reusing these exomes
  should treat these three as being of uncertain origin.
- RNA-seq, NanoString, RPPA and the drug-response data are unaffected.
