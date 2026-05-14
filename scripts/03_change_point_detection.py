"""
03_change_point_detection.py

Applies PELT change-point detection (RBF kernel) to each per-combination
feature series and writes one tidy results file:

  results/tables/change_points.csv

Per-series penalty tuning
-------------------------
The primary penalty is BIC-style: pen = c * log(n), where n is the series
length. The constant c is chosen per series by selecting the smallest c
from a grid that yields at most max_cp change points. This generalises the
elbow-criterion approach used in the manuscript while giving it a
statistical justification.

Sensitivity
-----------
A "grid" mode using the original manuscript penalty grid [0.5, 1, 2, 3, 5]
is also run for comparison and written to:

  results/tables/change_points_sensitivity_grid.csv

Bootstrap stability
-------------------
For each (combination, feature) the change-point year is recomputed on
500 year-resampled bootstraps; the proportion of bootstraps that recover
a change point within +/- 1 year of the primary estimate is reported.

  results/tables/change_point_stability.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ruptures as rpt

REPO_ROOT = Path(__file__).resolve().parent.parent
FEATURES_PATH = REPO_ROOT / "data" / "processed" / "mic_features.csv"
OUT_DIR = REPO_ROOT / "results" / "tables"

KEYS = ["pathogen", "antimicrobial", "country"]
FEATURES = [
    "p75_log2",
    "p85_log2",
    "p90_log2",
    "p95_log2",
    "p97_log2",
    "gmean_log2",
    "iqr_log2",
]
MAX_CP = 2
GRID_C_BIC = [0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
MANUSCRIPT_PENALTY_GRID = [0.5, 1.0, 2.0, 3.0, 5.0]
N_BOOTSTRAPS = 500
RNG = np.random.default_rng(20250513)


def pelt_change_points(series: np.ndarray, penalty: float) -> list[int]:
    """Run PELT with RBF kernel and return change-point indices (excl. final)."""
    if len(series) < 4:
        return []
    arr = series.reshape(-1, 1).astype(float)
    try:
        algo = rpt.Pelt(model="rbf", min_size=2, jump=1).fit(arr)
        cps = algo.predict(pen=float(penalty))
    except Exception:
        return []
    return [c for c in cps if c < len(series)]


def tune_penalty_bic(series: np.ndarray, max_cp: int = MAX_CP) -> tuple[float, list[int]]:
    """Pick the smallest c in GRID_C_BIC that yields <= max_cp change points.

    Returns (penalty_value, change_point_indices). penalty_value = c * log(n).
    """
    n = len(series)
    log_n = float(np.log(max(n, 2)))
    last_cps: list[int] = []
    last_pen = float("nan")
    for c in GRID_C_BIC:
        pen = c * log_n
        cps = pelt_change_points(series, pen)
        last_cps, last_pen = cps, pen
        if len(cps) <= max_cp:
            return pen, cps
    return last_pen, last_cps


def cps_to_years(series_years: list[int], cp_indices: list[int]) -> list[int]:
    """Convert ruptures' breakpoint indices to *boundary* years.

    A breakpoint at index k means a change beginning at series[k]; we
    therefore report the year at index k.
    """
    out = []
    for idx in cp_indices:
        if 0 <= idx < len(series_years):
            out.append(int(series_years[idx]))
    return out


def bootstrap_stability(
    series_years: list[int],
    values: np.ndarray,
    primary_year: int | None,
    n_boot: int = N_BOOTSTRAPS,
    tol: int = 1,
) -> float:
    """Proportion of bootstraps that recover a change point within
    tol years of primary_year. Returns NaN if primary_year is None."""
    if primary_year is None or len(values) < 4:
        return float("nan")
    years = np.array(series_years)
    n = len(values)
    hits = 0
    for _ in range(n_boot):
        idx = np.sort(RNG.choice(n, size=n, replace=True))
        boot_vals = values[idx]
        # Tune a BIC penalty on the bootstrap series and detect.
        _, cps = tune_penalty_bic(boot_vals)
        boot_years = [int(years[idx[c]]) for c in cps if c < len(idx)]
        if any(abs(by - primary_year) <= tol for by in boot_years):
            hits += 1
    return hits / n_boot


def detect_one(
    combo_df: pd.DataFrame, feature: str, penalty_mode: str, penalty_value: float | None
) -> dict:
    """Run a single PELT detection.

    penalty_mode in {"bic", "fixed"}.  For "fixed", penalty_value is used directly.
    """
    series_years = combo_df["year"].tolist()
    series = combo_df[feature].to_numpy()
    if penalty_mode == "bic":
        pen, cps = tune_penalty_bic(series)
    else:
        pen = float(penalty_value)
        cps = pelt_change_points(series, pen)
    cp_years = cps_to_years(series_years, cps)
    return {
        "feature": feature,
        "penalty_mode": penalty_mode,
        "penalty_value": pen,
        "change_point_indices": cps,
        "change_point_years": cp_years,
        "series_years": series_years,
        "series_values": series.tolist(),
    }


def main() -> int:
    if not FEATURES_PATH.exists():
        print(f"[03] ERROR: missing {FEATURES_PATH}. Run 02 first.", file=sys.stderr)
        return 1
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    features_df = pd.read_csv(FEATURES_PATH)

    primary_rows = []
    grid_rows = []
    stability_rows = []

    for (p, d, c), grp in features_df.groupby(KEYS):
        grp = grp.sort_values("year").reset_index(drop=True)
        print(f"[03] {p} - {d} - {c}  (n_years={len(grp)})")

        for feat in FEATURES:
            # Primary BIC-tuned detection
            res = detect_one(grp, feat, "bic", None)
            primary_rows.append({
                "pathogen": p,
                "antimicrobial": d,
                "country": c,
                "feature": feat,
                "n_years": len(grp),
                "penalty": round(res["penalty_value"], 4),
                "change_point_years": ";".join(map(str, res["change_point_years"])),
                "n_change_points": len(res["change_point_years"]),
            })

            # Stability check on the primary detection (use first CP year if present)
            primary_cp_year = res["change_point_years"][0] if res["change_point_years"] else None
            stab = bootstrap_stability(
                res["series_years"], np.array(res["series_values"]),
                primary_cp_year,
            )
            stability_rows.append({
                "pathogen": p,
                "antimicrobial": d,
                "country": c,
                "feature": feat,
                "primary_change_point_year": primary_cp_year,
                "bootstrap_stability_pm1yr": round(stab, 3) if not np.isnan(stab) else None,
                "n_bootstraps": N_BOOTSTRAPS,
            })

            # Sensitivity: original manuscript penalty grid
            for pen_value in MANUSCRIPT_PENALTY_GRID:
                res_g = detect_one(grp, feat, "fixed", pen_value)
                grid_rows.append({
                    "pathogen": p,
                    "antimicrobial": d,
                    "country": c,
                    "feature": feat,
                    "penalty": pen_value,
                    "change_point_years": ";".join(map(str, res_g["change_point_years"])),
                    "n_change_points": len(res_g["change_point_years"]),
                })

    pd.DataFrame(primary_rows).to_csv(OUT_DIR / "change_points.csv", index=False)
    pd.DataFrame(grid_rows).to_csv(OUT_DIR / "change_points_sensitivity_grid.csv", index=False)
    pd.DataFrame(stability_rows).to_csv(OUT_DIR / "change_point_stability.csv", index=False)

    print("\n[03] Wrote results/tables/change_points.csv (primary, BIC-tuned)")
    print("[03] Wrote results/tables/change_points_sensitivity_grid.csv (manuscript grid)")
    print("[03] Wrote results/tables/change_point_stability.csv (bootstrap)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
