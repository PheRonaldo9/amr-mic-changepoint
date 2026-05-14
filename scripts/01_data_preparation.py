"""
01_data_preparation.py

Loads the raw Vivli ATLAS extract, filters to the study scope, and writes
two analysis-ready files:

  - data/processed/analysis_dataset.csv       MIC distribution per stratum-year
  - data/processed/resistance_rates.csv       Annual %R per (pathogen, drug, country)

Study scope
-----------
Pathogens:    Escherichia coli, Klebsiella pneumoniae
Antimicrobials: Imipenem, Meropenem
Countries:    Israel, South Africa
Years:        2012-2023 (inclusive)
Per-year filter: stratum-year retained only if it has >= 3 distinct MIC
concentration records (manuscript Methods rule).

The raw file is expected at data/raw/vivli_atlas_extract.csv with columns:
  pathogen, family, antimicrobial, year, country,
  mic_value_mg_per_L, clsi_breakpoint_classification,
  isolate_count_absolute, isolate_count_percent, isolate_count_cumulative
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_PATH = REPO_ROOT / "data" / "raw" / "vivli_atlas_extract.csv"
PROCESSED_DIR = REPO_ROOT / "data" / "processed"

TARGET_PATHOGENS = ["Escherichia coli", "Klebsiella pneumoniae"]
TARGET_DRUGS = ["Imipenem", "Meropenem"]
TARGET_COUNTRIES = ["Israel", "South Africa"]
START_YEAR = 2012
END_YEAR = 2023
MIN_MIC_RECORDS_PER_YEAR = 3

CRITICAL_COLS = [
    "pathogen",
    "antimicrobial",
    "year",
    "country",
    "mic_value_mg_per_L",
    "isolate_count_absolute",
    "isolate_count_cumulative",
    "clsi_breakpoint_classification",
]


def load_raw(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    print(f"[01] Loaded raw extract: {len(df):,} records, "
          f"{df['year'].min()}-{df['year'].max()}")
    return df


def apply_filters(df: pd.DataFrame) -> pd.DataFrame:
    n0 = len(df)
    df = df[df["pathogen"].isin(TARGET_PATHOGENS)]
    df = df[df["antimicrobial"].isin(TARGET_DRUGS)]
    df = df[df["country"].isin(TARGET_COUNTRIES)]
    print(f"[01] After organism/drug/country filter: {len(df):,} of {n0:,}")

    df = df.dropna(subset=CRITICAL_COLS)
    print(f"[01] After dropping rows with missing critical fields: {len(df):,}")

    df = df[(df["year"] >= START_YEAR) & (df["year"] <= END_YEAR)]
    print(f"[01] After year filter ({START_YEAR}-{END_YEAR}): {len(df):,}")

    df = df.copy()
    df["year"] = df["year"].astype(int)
    df["mic_value_mg_per_L"] = df["mic_value_mg_per_L"].astype(float)
    df["isolate_count_absolute"] = df["isolate_count_absolute"].astype(int)
    return df


def enforce_min_records(df: pd.DataFrame) -> pd.DataFrame:
    """Drop stratum-years with < MIN_MIC_RECORDS_PER_YEAR distinct MIC rows."""
    keys = ["pathogen", "antimicrobial", "country", "year"]
    counts = df.groupby(keys).size().rename("n_mic_rows").reset_index()
    keep = counts[counts["n_mic_rows"] >= MIN_MIC_RECORDS_PER_YEAR][keys]
    df_out = df.merge(keep, on=keys, how="inner")
    dropped_strata = len(counts) - len(keep)
    print(f"[01] Dropped {dropped_strata} stratum-years with < "
          f"{MIN_MIC_RECORDS_PER_YEAR} MIC records.")
    print(f"[01] Final analysis dataset: {len(df_out):,} records.")
    return df_out


def compute_resistance_rates(df: pd.DataFrame) -> pd.DataFrame:
    """Annual %R per (pathogen, drug, country), weighting by isolate count."""
    rows = []
    keys = ["pathogen", "antimicrobial", "country"]
    for (p, d, c), grp in df.groupby(keys):
        for year, ygrp in grp.groupby("year"):
            n_total = ygrp["isolate_count_absolute"].sum()
            n_resistant = ygrp.loc[
                ygrp["clsi_breakpoint_classification"] == "Resistant",
                "isolate_count_absolute",
            ].sum()
            rate = (n_resistant / n_total) * 100 if n_total else np.nan
            rows.append({
                "pathogen": p,
                "antimicrobial": d,
                "country": c,
                "year": int(year),
                "n_isolates": int(n_total),
                "n_resistant": int(n_resistant),
                "resistance_pct": float(rate),
            })
    out = pd.DataFrame(rows).sort_values(keys + ["year"]).reset_index(drop=True)
    print(f"[01] Computed resistance rates for "
          f"{out.groupby(keys).ngroups} combinations.")
    return out


def main() -> int:
    if not RAW_PATH.exists():
        print(f"[01] ERROR: raw file not found at {RAW_PATH}", file=sys.stderr)
        return 1
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

    raw = load_raw(RAW_PATH)
    filt = apply_filters(raw)
    analysis = enforce_min_records(filt)
    rates = compute_resistance_rates(analysis)

    analysis.to_csv(PROCESSED_DIR / "analysis_dataset.csv", index=False)
    rates.to_csv(PROCESSED_DIR / "resistance_rates.csv", index=False)
    print(f"[01] Wrote analysis_dataset.csv "
          f"({len(analysis):,} rows) and resistance_rates.csv "
          f"({len(rates):,} rows) to {PROCESSED_DIR}")

    print("\n[01] Per-combination summary:")
    combos = analysis.groupby(
        ["pathogen", "antimicrobial", "country"]
    ).agg(
        annual_points=("year", "nunique"),
        n_isolates=("isolate_count_absolute", "sum"),
    ).reset_index()
    for _, row in combos.iterrows():
        print(f"    {row['pathogen']:<25} {row['antimicrobial']:<10} "
              f"{row['country']:<13} {row['annual_points']:>3} yrs "
              f"{int(row['n_isolates']):>5} isolates")
    print(f"    {'TOTAL':<50} "
          f"{int(combos['n_isolates'].sum()):>5} isolates")
    return 0


if __name__ == "__main__":
    sys.exit(main())
