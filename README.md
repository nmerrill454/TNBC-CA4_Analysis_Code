# Analysis code: TNBC 3D drug screening and multi-omic correlate platform

Code accompanying *"A functional multi-omic platform for nominating biomarkers and
combination therapies in triple-negative breast cancer"* (Merrill et al.,
*Cancer Research Communications*).

Each script is standalone and reads the published supplementary data files. No
raw sequencing data are required to reproduce the analyses here; the sequencing
data are deposited separately (see the manuscript's Data Availability
Statement).

## Contents

| Script | Language | What it produces in the paper |
|---|---|---|
| `R/00_dss3_scores.R` | R | Drug sensitivity scores (DSS3) from the fitted dose-response curves, using the DSS package v1.2 |
| `R/01_molecular_correlates.R` | R | Pearson correlations between DSS3 and each molecular readout, with FDR correction (Figs. 2-4; Supplementary Table 4) |
| `R/02_chemotherapy_average.R` | R | Average chemotherapy response and its correlates (Fig. 3; Supplementary Fig. 1) |
| `python/03_prioritize_compounds.py` | Python | Compound prioritization (mean DSS3 > 20, IQR > 20) and activity classes (Fig. 2; Supplementary Table 9) |
| `python/04_ca4_model_pipeline.py` | Python | CA4 five-gene model, nested cross-validation, permutation tests, PDX predictions (Fig. 5; Supplementary Tables 4, 11) |
| `python/05_proliferation_growth_rates.py` | Python | Growth rates from the ATP assay, crosstalk correction, doubling times (Supplementary Table 3) |
| `python/06_proliferation_vs_response.py` | Python | Growth rate and RNA proliferation score vs drug response (Supplementary Fig. 5; Supplementary Tables 6, 7) |
| `python/07_model_type_sensitivity.py` | Python | Sensitivity of the CA4 results to model type (cell line vs PDX) |
| `python/08_figures.py` | Python | Predicted-vs-observed scatter and combination-index heat maps |
| `python/09_kinase_tables.py` | Python | Peptide-level and upstream kinase analysis tables from the PamChip exports (Supplementary Tables 6 and 7) |
| `python/10_sn38_model_pipeline.py` | Python | SN-38 companion-target model and its PDX predictions |
| `ancestry/ancestry_admixture.sh` | shell | Supervised ADMIXTURE ancestry inference from the joint exome VCF |

## Sequencing workflows

`workflows/` holds the nf-core parameter files, sample sheets, capture
intervals and commands for the whole-exome and RNA sequencing runs, and
documents the PDX host/graft separation that precedes both.
`workflows/sample_specimen_mapping.csv` connects the sequencing identifiers to
the model names used in the manuscript.

## Notes that affect how results should be read

| Document | Covers |
|---|---|
| `docs/exome_identity_qc.md` | Three exomes failed sample-identity QC; no DNA variant result is reported in the paper |
| `docs/deviations.md` | The two QC steps skipped in the pipelines, and why the pipelines' own variant annotations were not used |
| `docs/enrichment_inputs.md` | The PANTHER and STRING analyses were run on different input sets |

## Requirements

R >= 4.2 with `readxl` and the `DSS` package v1.2 (not on CRAN; see
`R/00_dss3_scores.R` for the source and citation). Python >= 3.10 with
`pandas`, `numpy`, `scipy`, `scikit-learn`, `openpyxl`, `matplotlib`.
The ancestry script additionally needs `bcftools`, PLINK and ADMIXTURE.

## Processing steps not included here

- **NanoString normalization** was performed in nSolver (NanoString
  Technologies), which is proprietary software. Normalized log2 counts are
  provided as a supplementary table and the settings are described in the
  Methods.
- **Variant annotation** was performed in Golden Helix VarSeq v3.0.1, which is
  proprietary. The annotation sources and filter chain are listed in
  `workflows/wes/README.md`.
- **Kinase activity inference** upstream of `09_kinase_tables.py` was performed
  in BioNavigator (PamGene); that script assembles the exported results.

## Input files

Place the supplementary data files in `data/` and edit the paths at the top of
each script. The scripts expect the published supplementary tables rather than
internal lab paths.

## Reproducibility

Python scripts set a fixed random seed where resampling is used
(cross-validation, permutation tests, bootstraps). Rerunning a script
reproduces the published values.

## Citing the pipelines

- nf-core/sarek v3.8.1 - Hanssen et al., *NAR Genomics and Bioinformatics* 6:lqae031 (2024), doi:10.1093/nargab/lqae031; software doi:10.5281/zenodo.3476425
- nf-core/rnaseq v3.23.0 - doi:10.5281/zenodo.1400710
- nf-core - Ewels et al., *Nature Biotechnology* 38:276-278 (2020), doi:10.1038/s41587-020-0439-x

## License

MIT; see `LICENSE`.

## Citation

[add the article citation and DOI once published]
