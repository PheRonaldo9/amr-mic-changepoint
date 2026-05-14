"""
06_manuscript_tables.py

Builds clean, manuscript-ready tables that drop straight into the paper.

Outputs (in results/tables/):
  table1_dataset_summary.csv        Table 1 - dataset description per combination
  table2_performance_summary.csv    Table 2 - best feature per combination
                                      across the three windows (predictive,
                                      concurrent, combined) with F1, P, R,
                                      lead time and CP years
  table3_mann_kendall.csv           Mann-Kendall trend per combination

A markdown file is also produced for quick visual inspection:
  results/tables/manuscript_tables.md
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"

KEYS = ["pathogen", "antimicrobial", "country"]


def fmt(x, digits=2):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "—"
    if isinstance(x, float):
        return f"{x:.{digits}f}"
    return str(x)


def build_table1() -> pd.DataFrame:
    analysis = pd.read_csv(PROCESSED_DIR / "analysis_dataset.csv")
    rates = pd.read_csv(PROCESSED_DIR / "resistance_rates.csv")
    events = pd.read_csv(TABLES_DIR / "emergence_events.csv")
    events_primary = events[events.definition == "primary"]

    rows = []
    for (p, d, c), grp in analysis.groupby(KEYS):
        n_isolates = int(grp["isolate_count_absolute"].sum())
        years = sorted(grp["year"].unique().tolist())
        rate_combo = rates[(rates.pathogen == p) & (rates.antimicrobial == d) & (rates.country == c)].sort_values("year")
        first_r = rate_combo.iloc[0]["resistance_pct"]
        last_r = rate_combo.iloc[-1]["resistance_pct"]
        ev_years = events_primary[(events_primary.pathogen == p) & (events_primary.antimicrobial == d) & (events_primary.country == c)]["year"].tolist()
        rows.append({
            "Pathogen": p,
            "Antimicrobial": d,
            "Country": c,
            "Years": f"{years[0]}-{years[-1]} ({len(years)} yrs)",
            "Total isolates": n_isolates,
            "Resistance % (first yr)": fmt(first_r, 2),
            "Resistance % (last yr)": fmt(last_r, 2),
            "Emergence event years": ", ".join(str(y) for y in ev_years) if ev_years else "none",
        })
    return pd.DataFrame(rows)


def build_table2() -> pd.DataFrame:
    best = pd.read_csv(TABLES_DIR / "performance_best_by_window.csv")
    rows = []
    combos = best[KEYS].drop_duplicates().values.tolist()
    for (p, d, c) in combos:
        sub = best[(best.pathogen == p) & (best.antimicrobial == d) & (best.country == c)]
        row = {"Pathogen": p, "Antimicrobial": d, "Country": c}
        for w in ["predictive", "concurrent", "combined"]:
            r = sub[sub.window == w]
            if r.empty or pd.isna(r.iloc[0]["f1"]):
                row[f"{w}: best feature"] = "—"
                row[f"{w}: F1"] = "—"
                row[f"{w}: P/R"] = "—"
                row[f"{w}: lead (yr)"] = "—"
                row[f"{w}: CP years"] = "—"
            else:
                rr = r.iloc[0]
                row[f"{w}: best feature"] = rr["best_feature"]
                row[f"{w}: F1"] = fmt(rr["f1"], 2)
                row[f"{w}: P/R"] = f"{fmt(rr['precision'], 2)} / {fmt(rr['recall'], 2)}"
                row[f"{w}: lead (yr)"] = fmt(rr["mean_lead_time"], 1)
                row[f"{w}: CP years"] = str(rr["change_point_years"]) if pd.notna(rr["change_point_years"]) else "—"
        rows.append(row)
    return pd.DataFrame(rows)


def build_table3() -> pd.DataFrame:
    mk = pd.read_csv(TABLES_DIR / "mann_kendall.csv")
    return mk.rename(columns={
        "pathogen": "Pathogen", "antimicrobial": "Antimicrobial", "country": "Country",
        "n_years": "Years (n)", "tau": "Kendall's tau", "p_value": "p-value",
        "trend": "Trend", "slope": "Sen's slope (% / yr)",
    })[["Pathogen", "Antimicrobial", "Country", "Years (n)", "Kendall's tau",
        "p-value", "Trend", "Sen's slope (% / yr)"]]


def write_md(tables: dict[str, pd.DataFrame], out_path: Path) -> None:
    with out_path.open("w") as f:
        for title, df in tables.items():
            f.write(f"## {title}\n\n")
            f.write(df.to_markdown(index=False))
            f.write("\n\n")


def main() -> int:
    t1 = build_table1()
    t2 = build_table2()
    t3 = build_table3()
    t1.to_csv(TABLES_DIR / "table1_dataset_summary.csv", index=False)
    t2.to_csv(TABLES_DIR / "table2_performance_summary.csv", index=False)
    t3.to_csv(TABLES_DIR / "table3_mann_kendall.csv", index=False)
    write_md(
        {
            "Table 1. Dataset description by pathogen-drug-country combination": t1,
            "Table 2. Best-performing feature per detection window": t2,
            "Table 3. Mann-Kendall trend test on annual resistance proportions": t3,
        },
        TABLES_DIR / "manuscript_tables.md",
    )
    print("[06] Wrote table1_dataset_summary.csv")
    print("[06] Wrote table2_performance_summary.csv")
    print("[06] Wrote table3_mann_kendall.csv")
    print("[06] Wrote manuscript_tables.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
