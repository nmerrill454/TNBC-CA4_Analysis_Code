"""
03_prioritize_compounds.py

Compound prioritization: mean DSS3 > 20 and interquartile range > 20 across the
35 models, plus the activity classes reported in the Results.

Produces: Fig. 2 inputs and the Summary tab of the supplementary correlate table.

Note on the IQR: percentiles are computed by the (n+1)p method, as used by
GraphPad Prism. An interpolating method selects two fewer compounds.
"""
import numpy as np
import pandas as pd

DSS3_FILE = "data/dss3_readouts.xlsx"   # rows = models, columns = compounds
SHEET = "DSS3 Table"

def activity_class(mean_dss3: float) -> str:
    if mean_dss3 > 59:
        return "very active"
    if mean_dss3 > 30:
        return "active"
    if mean_dss3 > 21:
        return "semi-active"
    if mean_dss3 > 9:
        return "low active"
    return "inactive"

def main() -> None:
    d = pd.read_excel(DSS3_FILE, sheet_name=SHEET, header=1)
    d = d[d["Drug"].notna()].set_index("Drug")
    d = d.select_dtypes("number").astype(float)

    mean = d.mean()
    q1 = d.apply(lambda c: np.percentile(c, 25, method="weibull"))
    q3 = d.apply(lambda c: np.percentile(c, 75, method="weibull"))
    iqr = q3 - q1

    table = pd.DataFrame({"mean_DSS3": mean, "IQR": iqr})
    table["activity_class"] = table["mean_DSS3"].map(activity_class)
    table["prioritized"] = (table["mean_DSS3"] > 20) & (table["IQR"] > 20)
    table = table.sort_values("mean_DSS3", ascending=False)
    table.to_csv("compound_prioritization.csv")

    print(f"{len(table)} compounds; {int(table.prioritized.sum())} prioritized")
    print(table["activity_class"].value_counts().to_dict())

if __name__ == "__main__":
    main()
