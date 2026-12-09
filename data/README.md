# Input data

The scripts read the published supplementary data files. Place them here with
these names, or edit the path at the top of each script.

| Expected name | Supplementary item |
|---|---|
| `dss3_readouts.xlsx` | DSS3 readouts for all drugs and models |
| `molecular_characterization.xlsx` | Molecular characterization (DNA, RNA-seq, NanoString, RPPA) |
| `nanostring_expression.xlsx` | NanoString expression and CA4 subpanel predictions |
| `rnaseq_expression.xlsx` | RNA-seq expression matrix |
| `proliferation_raw.xlsx` | Per-well ATP proliferation data |

`09_kinase_tables.py` additionally expects the PamChip exports, named
`UKA_<PTK|STK>_01_<model>.csv` and `Limma_<PTK|STK>_1_<model>_enriched.csv`
for models MDA-MB-468 and SUM149.

Sequencing data are deposited separately; see the manuscript's Data
Availability Statement for accession numbers.
