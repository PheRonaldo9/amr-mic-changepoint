## Table 1. Dataset description by pathogen-drug-country combination

| Pathogen              | Antimicrobial   | Country      | Years              |   Total isolates |   Resistance % (first yr) |   Resistance % (last yr) | Emergence event years   |
|:----------------------|:----------------|:-------------|:-------------------|-----------------:|--------------------------:|-------------------------:|:------------------------|
| Escherichia coli      | Imipenem        | Israel       | 2012-2023 (12 yrs) |             1367 |                      0.93 |                     2.9  | none                    |
| Escherichia coli      | Imipenem        | South Africa | 2012-2023 (12 yrs) |             1304 |                      0    |                     0    | none                    |
| Escherichia coli      | Meropenem       | Israel       | 2012-2023 (11 yrs) |             1269 |                      0.93 |                     2.9  | none                    |
| Escherichia coli      | Meropenem       | South Africa | 2012-2023 (9 yrs)  |             1154 |                      0    |                     0    | none                    |
| Klebsiella pneumoniae | Imipenem        | Israel       | 2012-2023 (12 yrs) |             1280 |                     11.59 |                     2.86 | none                    |
| Klebsiella pneumoniae | Imipenem        | South Africa | 2012-2023 (12 yrs) |             1252 |                      0    |                    40.82 | 2017, 2020, 2022        |
| Klebsiella pneumoniae | Meropenem       | Israel       | 2012-2023 (12 yrs) |             1280 |                     11.59 |                     2.86 | none                    |
| Klebsiella pneumoniae | Meropenem       | South Africa | 2012-2023 (12 yrs) |             1352 |                      0    |                    37.76 | 2017, 2021, 2022        |

## Table 2. Best-performing feature per detection window

| Pathogen              | Antimicrobial   | Country      | predictive: best feature   | predictive: F1   | predictive: P/R   | predictive: lead (yr)   | predictive: CP years   | concurrent: best feature   | concurrent: F1   | concurrent: P/R   | concurrent: lead (yr)   | concurrent: CP years   | combined: best feature   | combined: F1   | combined: P/R   | combined: lead (yr)   | combined: CP years   |
|:----------------------|:----------------|:-------------|:---------------------------|:-----------------|:------------------|:------------------------|:-----------------------|:---------------------------|:-----------------|:------------------|:------------------------|:-----------------------|:-------------------------|:---------------|:----------------|:----------------------|:---------------------|
| Escherichia coli      | Imipenem        | Israel       | —                          | —                | —                 | —                       | —                      | —                          | —                | —                 | —                       | —                      | —                        | —              | —               | —                     | —                    |
| Escherichia coli      | Imipenem        | South Africa | —                          | —                | —                 | —                       | —                      | —                          | —                | —                 | —                       | —                      | —                        | —              | —               | —                     | —                    |
| Escherichia coli      | Meropenem       | Israel       | —                          | —                | —                 | —                       | —                      | —                          | —                | —                 | —                       | —                      | —                        | —              | —               | —                     | —                    |
| Escherichia coli      | Meropenem       | South Africa | —                          | —                | —                 | —                       | —                      | —                          | —                | —                 | —                       | —                      | —                        | —              | —               | —                     | —                    |
| Klebsiella pneumoniae | Imipenem        | Israel       | —                          | —                | —                 | —                       | —                      | —                          | —                | —                 | —                       | —                      | —                        | —              | —               | —                     | —                    |
| Klebsiella pneumoniae | Imipenem        | South Africa | p97_log2                   | 0.80             | 1.00 / 0.67       | 2.5                     | 2015;2017              | p95_log2                   | 0.50             | 1.00 / 0.33       | 0.0                     | 2017                   | p90_log2                 | 1.00           | 1.00 / 1.00     | 1.8                   | 2017;2019            |
| Klebsiella pneumoniae | Meropenem       | Israel       | —                          | —                | —                 | —                       | —                      | —                          | —                | —                 | —                       | —                      | —                        | —              | —               | —                     | —                    |
| Klebsiella pneumoniae | Meropenem       | South Africa | iqr_log2                   | 1.00             | 1.00 / 1.00       | 1.3                     | 2016;2020              | p90_log2                   | 0.40             | 0.50 / 0.33       | 0.0                     | 2015;2017              | iqr_log2                 | 1.00           | 1.00 / 1.00     | 1.3                   | 2016;2020            |

## Table 3. Mann-Kendall trend test on annual resistance proportions

| Pathogen              | Antimicrobial   | Country      |   Years (n) |   Kendall's tau |       p-value | Trend             |   Sen's slope (% / yr) |
|:----------------------|:----------------|:-------------|------------:|----------------:|--------------:|:------------------|-----------------------:|
| Escherichia coli      | Imipenem        | Israel       |          12 |          0.2879 |   0.184913    | no trend          |             0.0720976  |
| Escherichia coli      | Imipenem        | South Africa |          12 |          0.0152 |   1           | no trend          |             0          |
| Escherichia coli      | Meropenem       | Israel       |          11 |          0.2364 |   0.324484    | no trend          |             0.00925926 |
| Escherichia coli      | Meropenem       | South Africa |           9 |        nan      | nan           | insufficient data |           nan          |
| Klebsiella pneumoniae | Imipenem        | Israel       |          12 |         -0.4394 |   0.0542842   | no trend          |            -0.319086   |
| Klebsiella pneumoniae | Imipenem        | South Africa |          12 |          0.9394 |   2.87782e-05 | increasing        |             3.16455    |
| Klebsiella pneumoniae | Meropenem       | Israel       |          12 |         -0.303  |   0.192616    | no trend          |            -0.205953   |
| Klebsiella pneumoniae | Meropenem       | South Africa |          12 |          0.8485 |   0.000162276 | increasing        |             3.38016    |

