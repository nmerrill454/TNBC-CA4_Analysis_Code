# Sequencing workflows

DNA and RNA sequencing were processed with published nf-core pipelines, which
are public and citable. Deposited here is what is needed to reproduce our runs:
tool versions, references, parameters, sample sheets and the capture intervals.

| Folder | Contents |
|---|---|
| `wes/` | Whole-exome sequencing: nf-core/sarek v3.8.1, GRCh38, tumour-only calling |
| `rnaseq/` | RNA sequencing: nf-core/rnaseq v3.23.0, GRCh38 Ensembl 113 |
| `xengsort/` | PDX host/graft read separation, upstream of both pipelines |

`sample_specimen_mapping.csv` connects the three naming systems in use:

| Column | What it holds |
|---|---|
| `specimen_id` | the identifier used in the sample sheets and in the deposited FASTQ names |
| `analysis_sample_name` | the short name used in the bioinformatics outputs |
| `manuscript_model_name` | the model name as it appears in the manuscript and its figures |
| `material` | cell line or PDX |

Use `manuscript_model_name` to connect any result here to the paper. Ten of the
35 differ between the analysis and manuscript naming (the MUM, GUM, BC3 and
Vari068 models), so the mapping is not optional.

Paths in the parameter files have been replaced with `/path/to/...`. Everything
else is as run.

The whole-exome analysis was performed by Tusharika Rastogi; the RNA-seq
analysis and the documentation of both workflows by Gourab Mukherjee
(Merajver Lab, University of Michigan).
