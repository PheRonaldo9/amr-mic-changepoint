# amr-mic-changepoint

**Change-point detection in MIC percentile time series as an early warning
system for carbapenem resistance emergence in *Klebsiella pneumoniae* and
*Escherichia coli*: a retrospective analysis of the Vivli AMR Register
(Israel and South Africa, 2012–2023).**

This repository contains the data, analysis code and results that
accompany the manuscript submitted to *Wellcome Open Research*.

## Summary

We apply PELT change-point detection with a BIC-tuned penalty to
upper-percentile log₂(MIC) time series and other distributional features
derived from open Vivli/ATLAS surveillance data. We evaluate eight
pathogen–drug–country combinations (*E. coli* and *K. pneumoniae* tested
against imipenem and meropenem in Israel and South Africa, 2012–2023)
against pre-defined CLSI resistance emergence events under three
temporal detection windows.

**Headline findings**

- *K. pneumoniae* / imipenem / South Africa: P90 log₂(MIC) change points
  in 2017 and 2019 capture all three emergence events in the combined
  (0–3 yr) window (F1 = 1.00); the 2017 change point gives a 3-year
  predictive lead before the 2020 emergence event.
- *K. pneumoniae* / meropenem / South Africa: log₂(MIC) IQR change
  points in 2016 and 2020 predictively capture all three emergence
  events (F1 = 1.00, mean lead 1.3 yr).
- All four *E. coli* combinations and both *K. pneumoniae* / Israel
  combinations show no resistance emergence events (consistent with
  low/stable resistance or Israel's CRE containment programme,
  resistance falling from ~11.6 % in 2012 to ~1–3 % from 2014 onward).
- Mann-Kendall confirms statistically significant increasing trends
  only in the two *K. pneumoniae* South Africa series (p < 0.001).

## Repository layout

```
amr-mic-changepoint/
├── README.md
├── LICENSE                              MIT license
├── CITATION.cff                         Citation metadata (Zenodo picks this up)
├── requirements.txt                     Pinned Python dependencies
├── .gitignore
├── data/
│   ├── raw/
│   │   └── vivli_atlas_extract.csv      Raw export from the Vivli AMR Register
│   └── processed/
│       ├── analysis_dataset.csv         Filtered, study-scope MIC distribution
│       ├── resistance_rates.csv         Annual %R per combination
│       └── mic_features.csv             log₂(MIC) percentile / gmean / IQR series
├── scripts/
│   ├── 01_data_preparation.py
│   ├── 02_mic_percentile_extraction.py
│   ├── 03_change_point_detection.py
│   ├── 04_performance_evaluation.py
│   ├── 05_figures.py
│   └── 06_manuscript_tables.py
└── results/
    ├── tables/
    │   ├── change_points.csv                     primary (BIC-tuned) PELT
    │   ├── change_points_sensitivity_grid.csv    manuscript penalty grid
    │   ├── change_point_stability.csv            500-bootstrap stability
    │   ├── emergence_events.csv                  CLSI emergence by definition
    │   ├── performance_all.csv                   F1/P/R per feature per window
    │   ├── performance_best_by_window.csv        best feature per (combo, window)
    │   ├── mann_kendall.csv                      trend test on %R
    │   ├── table1_dataset_summary.csv            manuscript Table 1
    │   ├── table2_performance_summary.csv        manuscript Table 2
    │   ├── table3_mann_kendall.csv               manuscript Table 3
    │   └── manuscript_tables.md                  human-readable summary
    └── figures/                                  per-combination panels + heatmap
```

## How to reproduce

```bash
git clone https://github.com/<owner>/amr-mic-changepoint.git
cd amr-mic-changepoint
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python scripts/01_data_preparation.py
python scripts/02_mic_percentile_extraction.py
python scripts/03_change_point_detection.py     # ~30s; runs 500 bootstraps
python scripts/04_performance_evaluation.py
python scripts/05_figures.py
python scripts/06_manuscript_tables.py
```

The full pipeline takes about a minute on a laptop. All RNG draws use a
fixed seed (20250513) so the bootstrap stability numbers are exactly
reproducible.

## Data source

ATLAS Antibiotic Surveillance Program (Pfizer Inc.), accessed via the
Vivli AMR Register: <https://amr.vivli.org>. The extract bundled here
(`data/raw/vivli_atlas_extract.csv`) was downloaded under the Vivli
data-use terms.

## Methods overview

1. **Filtering.** Keep target pathogens (*E. coli*, *K. pneumoniae*),
   target drugs (imipenem, meropenem) and countries (Israel,
   South Africa). Restrict to 2012–2023 to give every stratum at
   least 8 annual data points. Drop stratum-years with fewer than 3
   MIC concentration rows.
2. **Features per year per stratum.** P75, P85, P90, P95, P97 of
   log₂(MIC); isolate-count-weighted log₂ geometric mean; log₂ IQR.
3. **Change-point detection.** PELT with RBF kernel via `ruptures`.
   Primary penalty is BIC-style (c·log n) with c chosen per series
   as the smallest value yielding ≤2 change points. The manuscript's
   original penalty grid `[0.5, 1, 2, 3, 5]` is also run as a
   sensitivity analysis.
4. **Emergence events.** A year y is an event if (a) %R crossed
   from <5 % to ≥5 %, (b) the year-on-year increase was ≥10 pp, or
   (c) %R crossed from <20 % to ≥20 %. A strict definition using
   only criteria (b) and (c) is also computed.
5. **Detection windows.** *Predictive* (lead 1–3 yr), *concurrent*
   (lead 0 yr), *combined* (lead 0–3 yr). For each window, TP =
   events matched by ≥1 CP within the window, FP = CPs not matching
   any event, FN = events not matched by any CP. F1 reported per
   (combination, feature, window).
6. **Bootstrap stability.** For each (combination, feature) series,
   500 year-resampled bootstraps; report the proportion of bootstraps
   that recover a change point within ±1 yr of the primary estimate.
7. **Trend testing.** Mann-Kendall (`pymannkendall`) on the annual
   resistance percentage series for each combination.

## License

Released under the [MIT License](LICENSE). The bundled dataset is
re-distributed under the Vivli AMR Register's data-use terms.

## Citation

If you use this code or its outputs, please cite both the Wellcome Open
Research article and this repository's Zenodo DOI. See `CITATION.cff`.
