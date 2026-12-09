"""
08_figures.py

Figures generated from the analysis outputs:
  - predicted vs observed CA4 DSS3 for the five tested PDXs (Fig. 5C)
  - combination-index heat maps for the CA4 + EGFR inhibitor and SN-38
    combination panels

Each function takes a tidy data frame and writes SVG, PDF and PNG.
"""
import itertools
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap

plt.rcParams["font.family"] = "Arial"
plt.rcParams["pdf.fonttype"] = 42

SYNERGY_CMAP = LinearSegmentedColormap.from_list(
    "synergy", ["#1b7f79", "#8fd0c9", "#ffffff", "#f4b183", "#c0392b"])

def exact_spearman_p(x, y):
    """Exact two-sided permutation p-value; practical for n <= 8."""
    rho = stats.spearmanr(x, y)[0]
    perms = list(itertools.permutations(range(len(y))))
    extreme = sum(abs(stats.spearmanr(x, np.asarray(y)[list(p)])[0]) >= abs(rho) - 1e-12
                  for p in perms)
    return rho, extreme / len(perms)

def predicted_vs_observed(df, out_stem, xlabel, ylabel, limit=80):
    """df: columns model, predicted, observed."""
    x, y = df["predicted"].to_numpy(float), df["observed"].to_numpy(float)
    n = len(x)
    fit = stats.linregress(x, y)
    r, p = stats.pearsonr(x, y)
    rho, p_exact = exact_spearman_p(x, y)

    fig, ax = plt.subplots(figsize=(4.0, 4.0))
    fig.subplots_adjust(left=0.20, right=0.96, top=0.92, bottom=0.17)
    grid = np.linspace(x.min(), x.max(), 100)
    line = fit.intercept + fit.slope * grid
    se = np.sqrt(((y - (fit.intercept + fit.slope * x)) ** 2).sum() / (n - 2))
    half = stats.t.ppf(0.975, n - 2) * se * np.sqrt(
        1 / n + (grid - x.mean()) ** 2 / ((x - x.mean()) ** 2).sum())
    ax.fill_between(grid, line - half, line + half, color="#1f78b4", alpha=0.15, lw=0)
    ax.plot([0, limit], [0, limit], color="#888", ls="--", lw=1.4)
    ax.plot(grid, line, color="#1f78b4", lw=2.0)
    ax.scatter(x, y, s=100, color="#e6550d", edgecolor="k", lw=0.9, zorder=4)
    for _, row in df.iterrows():
        ax.annotate(row["model"], (row["predicted"], row["observed"]),
                    xytext=(6, -12), textcoords="offset points", fontsize=9)
    ax.set_xlim(0, limit); ax.set_ylim(0, limit); ax.set_aspect("equal")
    ax.set_xlabel(xlabel, fontsize=13); ax.set_ylabel(ylabel, fontsize=13)
    ax.tick_params(labelsize=12)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(f"{out_stem}.{ext}", dpi=400)
    plt.close(fig)

    rmse = np.sqrt(((x - y) ** 2).mean())
    print(f"r = {r:.2f} (p = {p:.3f}); rho = {rho:.2f} (exact p = {p_exact:.3f}); "
          f"slope = {fit.slope:.2f}; intercept = {fit.intercept:.1f}; RMSE = {rmse:.1f}")

def combination_index_heatmap(ci, out_stem, row_label=""):
    """ci: data frame, rows = inhibitors, columns = (model, dose) pairs."""
    values = ci.to_numpy(float)
    scaled = np.log2(np.clip(values, 1 / 16, 16))
    norm = TwoSlopeNorm(vmin=-4, vcenter=0, vmax=4)

    fig, ax = plt.subplots(figsize=(0.7 * ci.shape[1] + 2.5, 0.45 * ci.shape[0] + 2.0))
    im = ax.imshow(np.ma.masked_invalid(scaled), cmap=SYNERGY_CMAP, norm=norm, aspect="auto")
    for i in range(ci.shape[0]):
        for j in range(ci.shape[1]):
            v = values[i, j]
            if np.isnan(v):
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor="#e6e6e6", lw=0))
                continue
            ax.text(j, i, f"{v:.2f}" if v < 10 else f"{v:.0f}", ha="center", va="center",
                    fontsize=8.2, color="white" if abs(scaled[i, j]) > 2.6 else "black")
    ax.set_yticks(range(ci.shape[0])); ax.set_yticklabels(ci.index, fontsize=12.5, fontweight="bold")
    ax.set_xticks(range(ci.shape[1])); ax.set_xticklabels(ci.columns, fontsize=8.5, rotation=90)
    ax.set_xticks(np.arange(-.5, ci.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-.5, ci.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", lw=1)
    ax.tick_params(which="both", length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.03)
    cb.set_ticks([-4, -2, 0, 2, 4]); cb.set_ticklabels(["0.06", "0.25", "1", "4", "16"])
    cb.set_label("Combination index", fontsize=10)
    fig.tight_layout()
    for ext in ("svg", "pdf", "png"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300)
    plt.close(fig)

if __name__ == "__main__":
    ca4 = pd.DataFrame({
        "model": ["MCI", "2001.075.258", "2001.075.274", "MUM12", "24016250"],
        "predicted": [10.0, 26.0, 41.2, 56.2, 68.1],
        "observed": [19.8, 40.8, 37.1, 50.1, 56.9],
    })
    predicted_vs_observed(ca4, "Fig5C_predicted_vs_observed",
                          "Predicted CA4 DSS$_3$", "Observed CA4 DSS$_3$")
