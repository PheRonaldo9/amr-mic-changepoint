"""
02_mic_percentile_extraction.py

Extracts annual MIC distributional features from the processed analysis
dataset and writes a single tidy features file:

  data/processed/mic_features.csv

For each (pathogen, drug, country, year), the following features are computed:

  p75_log2, p85_log2, p90_log2, p95_log2, p97_log2     percentile of log2(MIC)
  gmean_log2     isolate-count-weighted geometric mean of log2(MIC)
  iqr_log2       interquartile range in log2(MIC) space
  n_isolates     total isolates in the year-stratum

Percentiles are computed by walking the cumulative-percent column ascending
and selecting the lowest MIC at which the cumulative percent first reaches
the target percentile. This matches the approach used in the manuscript.

The log2 transformation reflects the doubling-dilution scale of clinical
susceptibility testing.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
IN_PATH = PROCESSED_DIR / "analysis_dataset.csv"
OUT_PATH = PROCESSED_DIR / "mic_features.csv"

PERCENTILES = [75, 85, 90, 95, 97]


def mic_at_percentile(year_df: pd.DataFrame, target_pct: float) -> float:
    """Return the lowest MIC at which cumulative_percent >= target_pct.

    Expects year_df sorted ascending by mic_value_mg_per_L.
    """
    cum = year_df["isolate_count_cumulative"].to_numpy()
    mics = year_df["mic_value_mg_per_L"].to_numpy()
    idx = np.searchsorted(cum, target_pct, side="left")
    if idx >= len(mics):
        idx = len(mics) - 1
    return float(mics[idx])


def weighted_gmean_log2(year_df: pd.DataFrame) -> float:
    """Isolate-count-weighted arithmetic mean of log2(MIC), i.e.
    log2 of the weighted geometric mean of MIC."""
    log2_mic = np.log2(year_df["mic_value_mg_per_L"].to_numpy())
    weights = year_df["isolate_count_absolute"].to_numpy()
    if weights.sum() == 0:
        return float("nan")
    return float(np.average(log2_mic, weights=weights))


def iqr_log2(year_df: pd.DataFrame) -> float:
    """IQR (P75 - P25) in log2(MIC) space, walking the cumulative column."""
    mics = year_df["mic_value_mg_per_L"].to_numpy()
    cum = year_df["isolate_count_cumulative"].to_numpy()
    i25 = min(np.searchsorted(cum, 25, side="left"), len(mics) - 1)
    i75 = min(np.searchsorted(cum, 75, side="left"), len(mics) - 1)
    return float(np.log2(mics[i75]) - np.log2(mics[i25]))


def main() -> int:
    if not IN_PATH.exists():
        print(f"[02] ERROR: missing {IN_PATH}. Run 01 first.", file=sys.stderr)
        return 1

    df = pd.read_csv(IN_PATH)
    keys = ["pathogen", "antimicrobial", "country"]
    out_rows = []

    for (p, d, c), grp in df.groupby(keys):
        grp = grp.sort_values(["year", "mic_value_mg_per_L"])
        for year, ygrp in grp.groupby("year"):
            ygrp = ygrp.sort_values("mic_value_mg_per_L")
            row = {
                "pathogen": p,
                "antimicrobial": d,
                "country": c,
                "year": int(year),
                "n_isolates": int(ygrp["isolate_count_absolute"].sum()),
                "n_mic_rows": len(ygrp),
            }
            for pct in PERCENTILES:
                row[f"p{pct}_mic"] = mic_at_percentile(ygrp, pct)
                row[f"p{pct}_log2"] = float(np.log2(row[f"p{pct}_mic"]))
            row["gmean_log2"] = weighted_gmean_log2(ygrp)
            row["iqr_log2"] = iqr_log2(ygrp)
            out_rows.append(row)

    out = pd.DataFrame(out_rows).sort_values(keys + ["year"]).reset_index(drop=True)
    out.to_csv(OUT_PATH, index=False)
    print(f"[02] Wrote {len(out):,} feature rows to {OUT_PATH}")

    print("\n[02] Feature coverage by combination:")
    for (p, d, c), g in out.groupby(keys):
        print(f"    {p:<25} {d:<10} {c:<13} {len(g):>3} years "
              f"({g['year'].min()}-{g['year'].max()})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
