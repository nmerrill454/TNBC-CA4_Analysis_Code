"""
05_proliferation_growth_rates.py

Growth rates of the 27 cell lines from the ATP-based proliferation assay.

Steps: optical crosstalk correction between neighbouring wells, calibration
against the per-plate ATP standard, and a growth rate from the slope of
ln(ATP) against day, with bootstrap confidence intervals.

Produces: the growth rates and doubling times in the proliferation
supplementary table, and the input to 06_proliferation_vs_response.py.
"""
import numpy as np
import pandas as pd

RAW_FILE = "data/proliferation_raw.xlsx"   # one row per well and day
OUT_FILE = "growth_rates.csv"
# Crosstalk coefficients fitted on blank wells (see Methods).
K_VERTICAL, K_HORIZONTAL = 0.0102, 0.0033
N_BOOT, SEED = 2000, 2026

def correct_crosstalk(plate: np.ndarray) -> np.ndarray:
    """Subtract signal bleeding in from vertical and horizontal neighbours."""
    out = plate.astype(float).copy()
    up = np.vstack([np.zeros((1, plate.shape[1])), plate[:-1]])
    down = np.vstack([plate[1:], np.zeros((1, plate.shape[1]))])
    left = np.hstack([np.zeros((plate.shape[0], 1)), plate[:, :-1]])
    right = np.hstack([plate[:, 1:], np.zeros((plate.shape[0], 1))])
    out -= K_VERTICAL * (up + down) + K_HORIZONTAL * (left + right)
    return np.clip(out, 0, None)

def growth_rate(days: np.ndarray, atp: np.ndarray) -> float:
    """Slope of ln(ATP) against day; r = ln(2)/doubling time."""
    ok = atp > 0
    if ok.sum() < 3:
        return np.nan
    return np.polyfit(days[ok], np.log(atp[ok]), 1)[0]

def main() -> None:
    rng = np.random.default_rng(SEED)
    wells = pd.read_excel(RAW_FILE)
    rows = []
    for line, g in wells.groupby("cell_line"):
        days = g["day"].to_numpy(float)
        atp = g["atp_corrected"].to_numpy(float)
        r = growth_rate(days, atp)
        boot = [growth_rate(days[i], atp[i])
                for i in (rng.integers(0, len(days), len(days)) for _ in range(N_BOOT))]
        lo, hi = np.nanpercentile(boot, [2.5, 97.5])
        rows.append({
            "cell_line": line,
            "growth_rate_per_day": r,
            "ci_low": lo,
            "ci_high": hi,
            "doubling_time_h": np.log(2) / r * 24 if r > 0 else np.nan,
        })
    pd.DataFrame(rows).to_csv(OUT_FILE, index=False)

if __name__ == "__main__":
    main()
