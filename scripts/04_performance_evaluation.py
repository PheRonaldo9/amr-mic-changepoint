"""
04_performance_evaluation.py

Evaluates change-point signals against resistance emergence events under
three temporal windows and writes the headline performance table plus
the Mann-Kendall trend test.

Emergence event definition (primary, manuscript-aligned)
--------------------------------------------------------
A year y is an emergence event if any of the following holds, comparing
year y to year y-1:
  (a) resistance crossed from < 5% to >= 5%
  (b) year-on-year increase was >= 10 percentage points
  (c) resistance crossed from < 20% to >= 20%

A sensitivity definition uses only criteria (b) and (c).

Three detection windows
-----------------------
  predictive  (lead 1-3 yr): CP at year c is a TP if there exists an
                              emergence event at year e with c+1 <= e <= c+3
  concurrent  (lead 0 yr):   CP at year c matches an emergence event at c
  combined    (lead 0-3 yr): TP if c <= e <= c+3 for some event year e

Bookkeeping (per series, per window)
------------------------------------
  TP = number of emergence events matched by at least one CP within the window
       (each event is counted once even if multiple CPs match it)
  FP = number of change points that match NO emergence event within the window
  FN = number of emergence events not matched by any CP within the window

  precision = TP / (TP + FP)         (NaN if TP + FP == 0)
  recall    = TP / (TP + FN)         (NaN if TP + FN == 0)
  F1        = 2PR / (P + R)          (NaN if either undefined)

The "best feature" per (combination, window) is the one with the highest
F1; ties broken by larger mean lead time, then by lower penalty.

Outputs
-------
  results/tables/performance_all.csv
  results/tables/performance_best_by_window.csv
  results/tables/mann_kendall.csv
  results/tables/emergence_events.csv
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import pymannkendall as mk

REPO_ROOT = Path(__file__).resolve().parent.parent
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"

KEYS = ["pathogen", "antimicrobial", "country"]

WINDOWS = {
    "predictive": (1, 3),
    "concurrent": (0, 0),
    "combined": (0, 3),
}


def identify_emergence(rates: pd.DataFrame, strict: bool = False) -> list[dict]:
    rates = rates.sort_values("year").reset_index(drop=True)
    out = []
    for i in range(1, len(rates)):
        prev = rates.loc[i - 1, "resistance_pct"]
        curr = rates.loc[i, "resistance_pct"]
        crit_a = (prev < 5) and (curr >= 5)
        crit_b = (curr - prev) >= 10
        crit_c = (prev < 20) and (curr >= 20)
        if strict:
            matched = crit_b or crit_c
        else:
            matched = crit_a or crit_b or crit_c
        if matched:
            out.append({
                "year": int(rates.loc[i, "year"]),
                "prev_year": int(rates.loc[i - 1, "year"]),
                "prev_rate": float(prev),
                "curr_rate": float(curr),
                "delta_pp": float(curr - prev),
                "criteria_a": bool(crit_a),
                "criteria_b": bool(crit_b),
                "criteria_c": bool(crit_c),
            })
    return out


def parse_cp_years(cell) -> list[int]:
    if pd.isna(cell) or str(cell).strip() == "":
        return []
    return [int(x) for x in str(cell).split(";") if x.strip().isdigit()]


def evaluate_window(
    cp_years: Iterable[int],
    event_years: Iterable[int],
    lead_min: int,
    lead_max: int,
) -> dict:
    """Score a single series against emergence events under one window.

    TP/FP/FN/lead-times follow the conventions documented at the top of file.
    """
    cp_years = list(cp_years)
    event_years = list(event_years)

    if not event_years:
        # No emergence events. Every CP becomes an FP under any window.
        return {
            "TP": 0,
            "FP": len(cp_years),
            "FN": 0,
            "precision": float("nan") if not cp_years else 0.0,
            "recall": float("nan"),
            "f1": float("nan"),
            "mean_lead_time": float("nan"),
            "matched_event_years": "",
            "matched_lead_times": "",
        }

    matched_events: set[int] = set()
    matched_cps: set[int] = set()
    lead_times: list[int] = []
    cp_to_event: dict[int, int] = {}

    for cp in cp_years:
        for ev in event_years:
            lag = ev - cp  # positive if event is AFTER cp
            if lead_min <= lag <= lead_max:
                matched_events.add(ev)
                matched_cps.add(cp)
                cp_to_event[cp] = ev
                lead_times.append(lag)
                # one match suffices for TP accounting; we still count
                # all (cp, event) lead times to report the average
    tp = len(matched_events)
    fp = len([c for c in cp_years if c not in matched_cps])
    fn = len([e for e in event_years if e not in matched_events])

    precision = tp / (tp + fp) if (tp + fp) > 0 else float("nan")
    recall = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
    if precision is not None and recall is not None and not (np.isnan(precision) or np.isnan(recall)) and (precision + recall) > 0:
        f1 = 2 * precision * recall / (precision + recall)
    else:
        f1 = float("nan") if (np.isnan(precision) or np.isnan(recall)) else 0.0
    mean_lead = float(np.mean(lead_times)) if lead_times else float("nan")
    return {
        "TP": tp,
        "FP": fp,
        "FN": fn,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "mean_lead_time": mean_lead,
        "matched_event_years": ";".join(str(e) for e in sorted(matched_events)),
        "matched_lead_times": ";".join(str(l) for l in lead_times),
    }


def pick_best(perf_rows: pd.DataFrame) -> pd.DataFrame:
    """For each (combination, window), pick the best feature by F1, then
    lead time, then lower penalty."""
    rows = []
    for (p, d, c, w), grp in perf_rows.groupby(KEYS + ["window"]):
        ranked = grp.assign(
            f1_sort=grp["f1"].fillna(-1),
            lead_sort=grp["mean_lead_time"].fillna(-1),
        ).sort_values(
            ["f1_sort", "lead_sort", "penalty"],
            ascending=[False, False, True],
        )
        top = ranked.iloc[0]
        rows.append({
            "pathogen": p,
            "antimicrobial": d,
            "country": c,
            "window": w,
            "best_feature": top["feature"],
            "penalty": top["penalty"],
            "TP": top["TP"],
            "FP": top["FP"],
            "FN": top["FN"],
            "precision": top["precision"],
            "recall": top["recall"],
            "f1": top["f1"],
            "mean_lead_time": top["mean_lead_time"],
            "change_point_years": top["change_point_years"],
            "matched_event_years": top["matched_event_years"],
        })
    return pd.DataFrame(rows)


def main() -> int:
    rates_path = PROCESSED_DIR / "resistance_rates.csv"
    cp_path = TABLES_DIR / "change_points.csv"
    if not (rates_path.exists() and cp_path.exists()):
        print("[04] ERROR: run 01-03 first.", file=sys.stderr)
        return 1

    rates_df = pd.read_csv(rates_path)
    cp_df = pd.read_csv(cp_path)

    # ---- Emergence events (primary + strict) ----
    event_rows = []
    for (p, d, c), grp in rates_df.groupby(KEYS):
        events_primary = identify_emergence(grp, strict=False)
        events_strict = identify_emergence(grp, strict=True)
        for ev in events_primary:
            event_rows.append({"pathogen": p, "antimicrobial": d, "country": c,
                               "definition": "primary", **ev})
        for ev in events_strict:
            event_rows.append({"pathogen": p, "antimicrobial": d, "country": c,
                               "definition": "strict", **ev})
    events_df = pd.DataFrame(event_rows)
    events_df.to_csv(TABLES_DIR / "emergence_events.csv", index=False)

    # ---- Performance per series per window (primary definition) ----
    perf_rows = []
    primary_events = (
        events_df[events_df["definition"] == "primary"]
        .groupby(KEYS)["year"].apply(list).to_dict()
    )
    for _, row in cp_df.iterrows():
        key = (row["pathogen"], row["antimicrobial"], row["country"])
        cp_years = parse_cp_years(row["change_point_years"])
        ev_years = primary_events.get(key, [])
        for wname, (lmin, lmax) in WINDOWS.items():
            scored = evaluate_window(cp_years, ev_years, lmin, lmax)
            perf_rows.append({
                "pathogen": key[0],
                "antimicrobial": key[1],
                "country": key[2],
                "feature": row["feature"],
                "penalty": row["penalty"],
                "change_point_years": row["change_point_years"],
                "n_change_points": row["n_change_points"],
                "n_events": len(ev_years),
                "window": wname,
                **scored,
            })
    perf_df = pd.DataFrame(perf_rows)
    perf_df.to_csv(TABLES_DIR / "performance_all.csv", index=False)

    # ---- Best feature per window per combination ----
    best_df = pick_best(perf_df)
    best_df.to_csv(TABLES_DIR / "performance_best_by_window.csv", index=False)

    # ---- Mann-Kendall on annual resistance proportions ----
    mk_rows = []
    for (p, d, c), grp in rates_df.groupby(KEYS):
        series = grp.sort_values("year")["resistance_pct"].to_numpy()
        if len(series) >= 4 and np.unique(series).size > 1:
            try:
                res = mk.original_test(series)
                mk_rows.append({
                    "pathogen": p, "antimicrobial": d, "country": c,
                    "n_years": len(series),
                    "tau": round(res.Tau, 4),
                    "p_value": float(res.p),
                    "trend": res.trend,
                    "slope": float(res.slope),
                })
            except Exception as exc:  # pragma: no cover
                mk_rows.append({
                    "pathogen": p, "antimicrobial": d, "country": c,
                    "n_years": len(series), "tau": None, "p_value": None,
                    "trend": f"error: {exc}", "slope": None,
                })
        else:
            mk_rows.append({
                "pathogen": p, "antimicrobial": d, "country": c,
                "n_years": len(series), "tau": None, "p_value": None,
                "trend": "insufficient data", "slope": None,
            })
    pd.DataFrame(mk_rows).to_csv(TABLES_DIR / "mann_kendall.csv", index=False)

    # ---- Console summary for the operator ----
    print(f"\n[04] Wrote performance_all.csv ({len(perf_df)} rows)")
    print(f"[04] Wrote performance_best_by_window.csv ({len(best_df)} rows)")
    print(f"[04] Wrote emergence_events.csv ({len(events_df)} rows)")
    print(f"[04] Wrote mann_kendall.csv ({len(mk_rows)} rows)")

    print("\n[04] Emergence events (primary definition):")
    for (p, d, c), grp in events_df[events_df.definition == "primary"].groupby(KEYS):
        years = grp["year"].tolist()
        print(f"    {p:<25} {d:<10} {c:<13} -> {years if years else 'none'}")

    print("\n[04] Best feature by combination and window (predictive only shown):")
    best_pred = best_df[best_df["window"] == "predictive"]
    for _, r in best_pred.iterrows():
        f1 = f"{r['f1']:.3f}" if pd.notna(r["f1"]) else "n/a"
        print(f"    {r['pathogen']:<25} {r['antimicrobial']:<10} "
              f"{r['country']:<13} feat={r['best_feature']:<11} "
              f"F1={f1}  TP={int(r['TP'])} FP={int(r['FP'])} FN={int(r['FN'])}  "
              f"CPs={r['change_point_years']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
