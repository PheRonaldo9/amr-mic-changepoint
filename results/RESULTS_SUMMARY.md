# Results Summary

This document summarises the outputs produced by running the pipeline
(`scripts/01_data_preparation.py` through `scripts/06_manuscript_tables.py`)
on the bundled Vivli ATLAS extract.

## Dataset (2012–2023)

| Combination | Years | Isolates | Resistance % start → end | Emergence events |
|---|---|---|---|---|
| *E. coli* / Imipenem / Israel | 12 | 1,367 | 0.93 → 2.90 | none |
| *E. coli* / Imipenem / South Africa | 12 | 1,304 | 0 → 0 | none |
| *E. coli* / Meropenem / Israel | 11 | 1,269 | 0.93 → 2.90 | none |
| *E. coli* / Meropenem / South Africa | 9 | 1,154 | 0 → 0 | none |
| *K. pneumoniae* / Imipenem / Israel | 12 | 1,280 | 11.59 → 2.86 | none |
| **K. pneumoniae / Imipenem / South Africa** | 12 | 1,252 | 0 → 40.82 | **2017, 2020, 2022** |
| *K. pneumoniae* / Meropenem / Israel | 12 | 1,280 | 11.59 → 2.86 | none |
| **K. pneumoniae / Meropenem / South Africa** | 12 | 1,352 | 0 → 37.76 | **2017, 2021, 2022** |
| **Total** |  | **10,258** |  | 6 events in 2 combinations |

## Mann–Kendall trend tests

Only the two South African *K. pneumoniae* combinations show a
statistically significant increasing trend in annual resistance %.

| Combination | Kendall's τ | p | Sen's slope (% / yr) |
|---|---|---|---|
| *K. pneumoniae* Imipenem South Africa | 0.94 | < 0.001 | +3.16 |
| *K. pneumoniae* Meropenem South Africa | 0.85 | < 0.001 | +3.38 |

All other combinations: p > 0.05. Notably *K. pneumoniae* Israel shows
*decreasing* (non-significant) trends (τ ≈ −0.30 to −0.44), consistent
with the documented effect of Israel's national CRE containment
programme on the 2007 outbreak.

## Headline change-point detection results

### *K. pneumoniae* / Imipenem / South Africa

- **Predictive window (1–3 yr lead):** the **P97 log₂(MIC)** series
  (with the P85, P90, and weighted geometric mean log₂(MIC) all tied)
  detects change points at 2015 and 2017, predictively flagging 2 of 3
  emergence events: **F1 = 0.80**, precision = 1.00, recall = 0.67,
  mean lead time = 2.5 yr.
- **Combined window (0–3 yr lead):** the **P90 log₂(MIC)** series
  detects change points at 2017 and 2019 and flags all three events:
  **F1 = 1.00**, mean lead time = 1.8 yr.
- **Bootstrap stability (500 replicates):** the 2017 P90 change point
  is recovered in 74 % of bootstraps (±1 yr); the 2017 P95 change
  point in 91 %.

### *K. pneumoniae* / Meropenem / South Africa

- **Predictive window (1–3 yr lead):** the **log₂(MIC) IQR** series
  detects change points at 2016 and 2020 and predictively flags all
  three emergence events: **F1 = 1.00**, mean lead time = 1.3 yr.
- The percentile-based features show concurrent but not consistently
  predictive performance for this series (best F1 = 0.40 at P90).

### All other combinations

No emergence events occurred in any other combination. Change points
detected in these series (e.g. 2014 in *K. pneumoniae* Israel
series; 2018 in *E. coli* Meropenem Israel) reflect the documented
resolution of Israel's CRE outbreak via national containment and small
non-resistance distributional shifts. Under the formal evaluation
they are counted as false positives; they do not correspond to clinical
emergence events.

## Sensitivity analyses

- **Manuscript penalty grid `[0.5, 1, 2, 3, 5]`:** see
  `results/tables/change_points_sensitivity_grid.csv`. The 2017 *K.
  pneumoniae* / Imipenem / South Africa change point is detected
  across the full grid for P90 and P97; the BIC-tuned penalty
  (~0.62) lies inside this range.
- **Strict emergence definition (only ≥10 pp jump or crossing 20 %
  threshold, no ≥5 % crossing):** unchanged conclusions for both
  South Africa *K. pneumoniae* combinations.

## How these results differ from earlier versions

This pipeline supersedes the earlier `amr_change_point_retrospective.py`
script in two key ways:

1. **Log₂ transformation:** percentile change-point detection is now
   performed on log₂(MIC), the natural scale of the doubling-dilution
   susceptibility assay. This is essential — without it, the 2017 shift
   from MIC = 0.5 to MIC = 2 mg/L (a doubling-dilution jump worth two
   binary "doublings") was being downweighted relative to the absolute
   change.
2. **False-positive accounting:** false positives are now counted as
   change points that fail to match any emergence event within the
   target window, rather than as the global excess of change points
   over true positives. This correction resolves the contradictory
   results in the earlier code, where the original script reported
   "F1 = 1.00" for *E. coli* Meropenem South Africa despite there being
   no emergence events to predict.
