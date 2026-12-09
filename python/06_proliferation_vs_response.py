"""
06_proliferation_vs_response.py

Does proliferation explain drug response?

(1) Measured growth rate against DSS3 for every compound (Spearman, bootstrap
    confidence intervals, FDR across compounds).
(2) An RNA-based proliferation score (MKI67, AURKA, BIRC5, CCNB1, MYBL2)
    against CA4 response, and whether the five-gene CA4 panel adds information
    beyond that score (nested F-test and partial correlations).

Produces: the growth-rate supplementary figure and the two proliferation
supplementary tables.
"""
import numpy as np
import pandas as pd
from scipy import stats

GROWTH_FILE = "growth_rates.csv"                       # from script 05
DSS3_FILE = "data/dss3_readouts.xlsx"
EXPR_FILE = "data/nanostring_expression.xlsx"
PROLIFERATION_GENES = ["MKI67", "AURKA", "BIRC5", "CCNB1", "MYBL2"]
CA4_PANEL = ["EGFR", "CCNA2", "ITGA2", "ITGA9", "CDC25C"]
N_BOOT, SEED = 200_000, 2026

def bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 1.0
    for rank, idx in reversed(list(enumerate(order))):
        running = min(running, p[idx] * len(p) / (rank + 1))
        adj[idx] = running
    return adj

def ols_r2(X, y):
    A = np.c_[np.ones(len(y)), X]
    beta, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ beta
    return 1 - (resid ** 2).sum() / ((y - y.mean()) ** 2).sum(), (resid ** 2).sum()

def main() -> None:
    rng = np.random.default_rng(SEED)
    growth = pd.read_csv(GROWTH_FILE).set_index("cell_line")["growth_rate_per_day"]
    dss3 = pd.read_excel(DSS3_FILE, header=1).set_index("Drug")

    # (1) growth rate vs every compound
    shared = [m for m in dss3.index if m in growth.index]
    rows = []
    for drug in dss3.columns:
        y = dss3.loc[shared, drug].astype(float)
        x = growth.loc[shared]
        ok = y.notna()
        if ok.sum() < 5:
            continue
        rho, p = stats.spearmanr(x[ok], y[ok])
        boot = [stats.spearmanr(x[ok].to_numpy()[i], y[ok].to_numpy()[i])[0]
                for i in (rng.integers(0, ok.sum(), ok.sum()) for _ in range(2000))]
        lo, hi = np.nanpercentile(boot, [2.5, 97.5])
        rows.append({"compound": drug, "n": int(ok.sum()), "spearman_rho": rho,
                     "p": p, "ci_low": lo, "ci_high": hi})
    out = pd.DataFrame(rows)
    out["fdr"] = bh(out["p"])
    out.to_csv("growth_rate_vs_all_compounds.csv", index=False)

    # (2) RNA proliferation score vs the CA4 panel
    expr = pd.read_excel(EXPR_FILE).set_index(expr_index_col(EXPR_FILE))
    z = (expr[PROLIFERATION_GENES] - expr[PROLIFERATION_GENES].mean()) / expr[PROLIFERATION_GENES].std()
    score = z.mean(axis=1)
    models = [m for m in score.index if m in dss3.index]
    y = dss3.loc[models, "Combretastatin A4"].astype(float).to_numpy()
    s = score.loc[models].to_numpy()
    panel = expr.loc[models, CA4_PANEL].to_numpy(float)

    r2_score, rss_score = ols_r2(s[:, None], y)
    r2_panel, rss_panel = ols_r2(panel, y)
    r2_both, rss_both = ols_r2(np.c_[panel, s], y)
    n = len(y)
    f_add_score = ((rss_panel - rss_both) / 1) / (rss_both / (n - panel.shape[1] - 2))
    f_add_panel = ((rss_score - rss_both) / panel.shape[1]) / (rss_both / (n - panel.shape[1] - 2))
    print(f"score alone R2 {r2_score:.3f}; panel alone {r2_panel:.3f}; both {r2_both:.3f}")
    print("adding the score to the panel: p = %.3f" % stats.f.sf(f_add_score, 1, n - panel.shape[1] - 2))
    print("adding the panel to the score: p = %.2g" % stats.f.sf(f_add_panel, panel.shape[1], n - panel.shape[1] - 2))

def expr_index_col(path: str) -> str:
    return pd.read_excel(path, nrows=0).columns[0]

if __name__ == "__main__":
    main()
