#!/usr/bin/env python3
"""
09_kinase_tables.py

Assembles Supplementary Tables 6 and 7 from the BioNavigator/PamChip analysis
exports (peptide-level limma results and upstream kinase analysis scores) for
the two endpoint xenograft experiments.

Inputs (place in data/, one pair per model and array type):
    UKA_PTK_01_<model>.csv          upstream kinase analysis, tyrosine arrays
    UKA_STK_01_<model>.csv          upstream kinase analysis, Ser/Thr arrays
    Limma_PTK_1_<model>_enriched.csv   peptide-level limma, tyrosine arrays
    Limma_STK_1_<model>_enriched.csv   peptide-level limma, Ser/Thr arrays

Outputs:
    Supplementary_Table_6_peptide_level_kinase.xlsx
    Supplementary_Table_7_upstream_kinase_analysis.xlsx

The treatment-arm codes used by the instrument software are translated to the
arm names used in the manuscript:
    Control -> Vehicle, T01 -> CA4P, T02 -> EGFR inhibitor, T03 -> Combination
"""

import os
import pandas as pd

DATA_DIR = "data"
OUT_DIR = "."

# model -> the EGFR inhibitor that model's combination arm received
MODELS = {"MDA-MB-468": "Osimertinib", "SUM149": "Poziotinib"}
ARRAYS = {"PTK": "Tyrosine kinase (PTK)", "STK": "Serine/threonine kinase (STK)"}
ARMS = {"Control": "Vehicle", "T01": "CA4P", "T02": "EGFR inhibitor", "T03": "Combination"}

UKA_FINAL_SCORE_CUTOFF = 1.3   # BioNavigator's conventional threshold
PEPTIDE_FDR_CUTOFF = 0.05


def rename_contrast(contrast):
    """'T03 vs T01' -> 'Combination vs CA4P'."""
    left, right = [part.strip() for part in contrast.split(" vs ")]
    return f"{ARMS[left]} vs {ARMS[right]}"


def load(kind, array, model):
    stem = {"uka": f"UKA_{array}_01_{model}", "limma": f"Limma_{array}_1_{model}_enriched"}[kind]
    path = os.path.join(DATA_DIR, stem + ".csv")
    frame = pd.read_csv(path)
    frame.insert(0, "Contrast", frame["contrast"].map(rename_contrast))
    frame.insert(0, "Array", ARRAYS[array])
    frame.insert(0, "EGFR inhibitor", MODELS[model])
    frame.insert(0, "Model", model)
    return frame


def build_uka():
    frames = [load("uka", array, model) for model in MODELS for array in ARRAYS]
    out = pd.concat(frames, ignore_index=True)
    out = out.rename(columns={
        "Kinase Name": "Kinase",
        "Kinase Uniprot ID": "UniProt ID",
        "entrezid": "Entrez ID",
        "Kinase Group": "Kinase group",
        "Kinase Family": "Kinase family",
        "Final score rank": "Final score rank (within contrast)",
        "Significance Score": "Significance score",
        "Specificity Score": "Specificity score",
        "Kinase Statistic": "Kinase statistic",
        "Peptide set size": "Peptide set size",
    })
    flag = f"Significant (final score > {UKA_FINAL_SCORE_CUTOFF})"
    out[flag] = ["Yes" if score > UKA_FINAL_SCORE_CUTOFF else "No" for score in out["Final score"]]
    columns = ["Model", "EGFR inhibitor", "Array", "Contrast", "Kinase", "UniProt ID",
               "Entrez ID", "Kinase group", "Kinase family", "Final score",
               "Final score rank (within contrast)", "Significance score",
               "Specificity score", "Kinase statistic", "Peptide set size", flag]
    return out[columns]


def build_peptide():
    frames = [load("limma", array, model) for model in MODELS for array in ARRAYS]
    out = pd.concat(frames, ignore_index=True)
    out = out.rename(columns={
        "ID": "Peptide ID",
        "Sequence": "Peptide sequence",
        "UniprotName": "Protein (UniProt name)",
        "UniprotID": "UniProt ID",
        "SeqSimilarity": "Sequence similarity",
        "entrezid": "Entrez ID",
        "LogFC": "log2 fold change",
        "P": "P value",
        "FDR": "FDR",
    })
    flag = f"Significant (FDR < {PEPTIDE_FDR_CUTOFF})"
    out[flag] = ["Yes" if value < PEPTIDE_FDR_CUTOFF else "No" for value in out["FDR"]]
    columns = ["Model", "EGFR inhibitor", "Array", "Contrast", "Peptide ID", "Peptide sequence",
               "Protein (UniProt name)", "UniProt ID", "Sequence similarity", "Entrez ID",
               "log2 fold change", "P value", "FDR", flag]
    return out[columns]


if __name__ == "__main__":
    uka = build_uka()
    peptide = build_peptide()
    uka.to_excel(os.path.join(OUT_DIR, "Supplementary_Table_7_upstream_kinase_analysis.xlsx"),
                 sheet_name="UKA_results", index=False)
    peptide.to_excel(os.path.join(OUT_DIR, "Supplementary_Table_6_peptide_level_kinase.xlsx"),
                     sheet_name="Peptide_level_results", index=False)
    print(f"Table 7: {len(uka)} kinase x contrast rows, "
          f"{(uka.iloc[:, -1] == 'Yes').sum()} above the final-score cutoff")
    print(f"Table 6: {len(peptide)} peptide x contrast rows, "
          f"{(peptide.iloc[:, -1] == 'Yes').sum()} significant")
