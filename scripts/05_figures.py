"""
05_figures.py

Generates publication-quality figures for the manuscript.

Per-combination panel figures (8 total)
---------------------------------------
For each (pathogen, drug, country):
  - Top panel: log2(MIC) percentile series (P75, P90, P97), with the BIC-tuned
    primary change point of the best predictive feature marked.
  - Bottom panel: annual resistance proportion (%), with emergence-event
    years marked.

Summary figure (1)
------------------
Heatmap of F1 by (combination x feature x window).

Output: results/figures/*.png
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 200,
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

REPO_ROOT = Path(__file__).resolve().parent.parent
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"
FIG_DIR = REPO_ROOT / "results" / "figures"

KEYS = ["pathogen", "antimicrobial", "country"]


def parse_cp_years(cell) -> list[int]:
    if pd.isna(cell) or str(cell).strip() == "":
        return []
    return [int(x) for x in str(cell).split(";") if x.strip().lstrip("-").isdigit()]


def panel_figure(
    features: pd.DataFrame,
    rates: pd.DataFrame,
    events: pd.DataFrame,
    cps: pd.DataFrame,
    best_combined: pd.DataFrame,
    p: str, d: str, c: str,
) -> Path:
    """Build a two-panel figure for one (p, d, c) combination."""
    feat_combo = features[(features.pathogen == p) & (features.antimicrobial == d) & (features.country == c)].sort_values("year")
    rate_combo = rates[(rates.pathogen == p) & (rates.antimicrobial == d) & (rates.country == c)].sort_values("year")
    event_years = events[(events.pathogen == p) & (events.antimicrobial == d) & (events.country == c) & (events.definition == "primary")]["year"].tolist()

    # Pick the best feature in the COMBINED window for marking change points
    bc = best_combined[(best_combined.pathogen == p) & (best_combined.antimicrobial == d) & (best_combined.country == c) & (best_combined.window == "combined")]
    if not bc.empty and pd.notna(bc.iloc[0]["f1"]):
        best_feat = bc.iloc[0]["best_feature"]
        cp_years_best = parse_cp_years(bc.iloc[0]["change_point_years"])
    else:
        best_feat = "p90_log2"
        cp_years_best = []

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(8.5, 6.5), sharex=True,
        gridspec_kw={"height_ratios": [2.2, 1.0]},
    )

    # Top: log2 MIC percentile trajectories
    years = feat_combo["year"].to_numpy()
    palette = {"p75_log2": "#9ecae1", "p90_log2": "#3182bd", "p97_log2": "#08306b"}
    labels = {"p75_log2": "P75", "p90_log2": "P90", "p97_log2": "P97"}
    for feat in ["p75_log2", "p90_log2", "p97_log2"]:
        if feat in feat_combo.columns:
            ax1.plot(years, feat_combo[feat], marker="o", lw=1.6,
                     color=palette[feat], label=labels[feat])

    if best_feat not in {"p75_log2", "p90_log2", "p97_log2"} and best_feat in feat_combo.columns:
        ax1.plot(years, feat_combo[best_feat], marker="s", lw=1.6,
                 color="#e6550d", label=f"best feature ({best_feat})")

    for cp_year in cp_years_best:
        ax1.axvline(cp_year, color="#e6550d", ls="--", lw=1.2, alpha=0.9)
        ax1.text(cp_year, ax1.get_ylim()[1], f" CP {cp_year}",
                 color="#e6550d", va="top", ha="left", fontsize=8)
    for ev in event_years:
        ax1.axvline(ev, color="#31a354", ls=":", lw=1.2, alpha=0.9)

    italic = "$\\mathit{" + p.replace(" ", "\\,") + "}$"
    ax1.set_title(f"{italic} — {d} — {c}", fontsize=11)
    ax1.set_ylabel("log$_2$(MIC) percentile (mg/L)")
    ax1.legend(loc="upper left", frameon=False, fontsize=9)
    ax1.grid(alpha=0.3, ls=":")

    # Bottom: annual resistance proportion
    ax2.plot(rate_combo["year"], rate_combo["resistance_pct"],
             marker="o", color="#31a354", lw=1.6, label="% Resistant (CLSI)")
    for ev in event_years:
        ax2.axvline(ev, color="#31a354", ls=":", lw=1.2, alpha=0.9)
        ax2.text(ev, ax2.get_ylim()[1] * 0.95, f" event {ev}",
                 color="#31a354", va="top", ha="left", fontsize=8)
    ax2.set_ylabel("% Resistant")
    ax2.set_xlabel("Year")
    ax2.grid(alpha=0.3, ls=":")
    ax2.legend(loc="upper left", frameon=False, fontsize=9)

    plt.tight_layout()
    fname = f"figure_{p.replace(' ', '_')}_{d}_{c.replace(' ', '_')}.png"
    out = FIG_DIR / fname
    plt.savefig(out, bbox_inches="tight")
    plt.close()
    return out


def heatmap_figure(perf_all: pd.DataFrame) -> Path:
    """One figure: heatmap of F1 across feature x combination, faceted by window."""
    features_order = ["p75_log2", "p85_log2", "p90_log2", "p95_log2",
                      "p97_log2", "gmean_log2", "iqr_log2"]
    perf_all = perf_all.assign(
        combo=lambda x: x["pathogen"].str.replace(
            "Escherichia coli", "E. coli").str.replace(
            "Klebsiella pneumoniae", "K. pneu.")
        + "\n" + x["antimicrobial"].str[:4] + " " + x["country"].str[:3]
    )
    combos = sorted(perf_all["combo"].unique())
    windows = ["predictive", "concurrent", "combined"]

    fig, axes = plt.subplots(1, 3, figsize=(12, 4.6), sharey=True)
    for ax, w in zip(axes, windows):
        sub = perf_all[perf_all.window == w]
        mat = np.full((len(features_order), len(combos)), np.nan)
        for i, feat in enumerate(features_order):
            for j, combo in enumerate(combos):
                cell = sub[(sub.feature == feat) & (sub.combo == combo)]
                if not cell.empty and pd.notna(cell.iloc[0]["f1"]):
                    mat[i, j] = cell.iloc[0]["f1"]
        im = ax.imshow(mat, aspect="auto", cmap="Blues", vmin=0, vmax=1)
        ax.set_xticks(range(len(combos)))
        ax.set_xticklabels(combos, rotation=45, ha="right", fontsize=7)
        ax.set_yticks(range(len(features_order)))
        ax.set_yticklabels(features_order)
        ax.set_title(f"{w.title()} window")
        for i in range(len(features_order)):
            for j in range(len(combos)):
                v = mat[i, j]
                if np.isnan(v):
                    ax.text(j, i, "—", ha="center", va="center", fontsize=7, color="#888")
                else:
                    color = "white" if v > 0.6 else "black"
                    ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7, color=color)
    fig.colorbar(im, ax=axes, shrink=0.7, label="F1 score")
    plt.suptitle("F1 score by feature, combination, and detection window")
    out = FIG_DIR / "figure_f1_heatmap.png"
    plt.savefig(out, bbox_inches="tight")
    plt.close()
    return out


def main() -> int:
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    features = pd.read_csv(PROCESSED_DIR / "mic_features.csv")
    rates = pd.read_csv(PROCESSED_DIR / "resistance_rates.csv")
    events = pd.read_csv(TABLES_DIR / "emergence_events.csv")
    cps = pd.read_csv(TABLES_DIR / "change_points.csv")
    best = pd.read_csv(TABLES_DIR / "performance_best_by_window.csv")
    perf_all = pd.read_csv(TABLES_DIR / "performance_all.csv")

    out_files = []
    for (p, d, c), _ in features.groupby(KEYS):
        out_files.append(panel_figure(features, rates, events, cps, best, p, d, c))
    out_files.append(heatmap_figure(perf_all))

    print(f"[05] Wrote {len(out_files)} figures to {FIG_DIR}")
    for f in out_files:
        print(f"    {f.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
