# Data dictionary and provenance

Version 1.0 | Frozen retrieval December 1, 2026 | Latest week November 7, 2026

## Dataset inventory

| File (relative to repository root) | Grain / purpose | Snapshot rows |
|---|---|---:|
| `data/raw/06_NVSN_WEEKLY_PATHOGEN_DETECTIONS.csv` | CDC weekly pathogen data (`r229-z6ma`) | 477 |
| `data/raw/07_NVSN_HISTORICAL_POSITIVITY.csv` | CDC historical positivity (`kipu-qxy8`) | 47,025 |
| `data/processed/NVSN_WEEKLY_PATHOGENS.csv` | Week × pathogen, standardized | 477 |
| `data/processed/NVSN_WEEKLY_ENROLLMENT.csv` | One record per week | 53 |
| `data/processed/NVSN_HISTORICAL_COMPLETE.csv` | Week × pathogen × age classification; includes exclusions | 47,025 |
| `data/processed/NVSN_OVERALL_PRIMARY.csv` | Eligible overall records | 4,144 |
| `data/processed/NVSN_AGE_BROAD_PRIMARY.csv` | Eligible broad-age records | 12,251 |
| `data/processed/NVSN_AGE_DETAILED_PRIMARY.csv` | Eligible detailed-age records | 25,748 |

Raw coverage: historical Oct 7, 2017–Nov 7, 2026; rolling Nov 8, 2025–Nov 7, 2026. Counts are series-week records, not participants. The source CSVs may contain additional fields not used by preprocessing; this dictionary describes the fields consumed by Script 03, not a complete CDC schema.

## Raw fields used

| Field | Source | Interpretation |
|---|---|---|
| `mmwr_week_end` | Both | Source week-ending date; first ten characters parsed as date |
| `mmwr_week` | Both | Source MMWR week number |
| `pathogen` | Both | Pathogen category |
| `pct_positive` | Both | Weekly percent positive (0–100) |
| `n_enrolled` | Weekly | Weekly enrollment repeated across pathogen rows |
| `age_group` | Historical | Source age classification; leading `---` and surrounding whitespace stripped |
| `footnote` | Historical | Source annotation, including small-denominator warning |

## Processed fields

| Variable | Type | Definition / validation |
|---|---|---|
| `week_date` | Date | Week-ending date, ISO YYYY-MM-DD |
| `year` | Integer | Calendar year of week-ending date, not MMWR year |
| `month` | Integer | Calendar month 1–12 (historical only) |
| `week` | Integer | Original MMWR week number |
| `season` | Character | July–June label, e.g. 2025-2026 (historical only) |
| `pathogen` | Character | One of nine source categories |
| `age_group` | Character / factor | One of 11 age classifications (historical only) |
| `positivity` | Numeric | Percent positive, 0–100 or missing |
| `small_denominator` | Logical | TRUE when footnote matches `fewer than 10`, case-insensitive |
| `footnote` | Character | Original source annotation; may be missing |
| `enrollment` | Numeric | Nonnegative whole-number weekly enrollment (weekly files only) |

The weekly pathogen file contains `week_date, year, week, pathogen, enrollment, positivity`; enrollment file contains `week_date, year, week, enrollment`; historical files contain the historical fields listed above. Primary files retain the same historical columns. Unique keys: weekly (`week_date`, `pathogen`); enrollment (`week_date`); historical (`week_date`, `pathogen`, `age_group`).

## Allowed categories

Pathogens: Adenovirus; EV-D68; HCOV (seasonal human coronaviruses); HMPV (human metapneumovirus); Influenza; PIV (parainfluenza); RSV; RV/EV (rhinovirus/enterovirus); SARS-CoV-2.

Age schemes:

- Overall: `All`.
- Broad: `0-11 months`, `12-59 months`, `5-17 years`.
- Detailed: `0-2 months`, `3-5 months`, `6-11 months`, `12-23 months`, `24-59 months`, `5-11 years`, `12-17 years`.

Never sum across schemes or treat overall as independent of the age strata. Pathogen categories may also overlap. No patient-level IDs or pathogen-specific test denominators are available.

## Eligibility audit

| Scheme | Complete | Eligible | Excluded |
|---|---:|---:|---:|
| Overall | 4,275 | 4,144 | 131 |
| Broad | 12,825 | 12,251 | 574 |
| Detailed | 29,925 | 25,748 | 4,177 |
| Total | 47,025 | 42,143 | 4,882 |

Exclusions: 1,386 missing positivity and 3,496 small-denominator flags with no overlap. Do not impute missing outcome as zero. Use `output/qc/19_NVSN_PREPROCESSING_SUMMARY.csv`, `20_NVSN_MISSINGNESS_CHECK.csv` and the exclusion audit for verification.

## Key derived analytical fields

| Field | Output context | Meaning |
|---|---|---|
| `origin` | Forecasts | Latest allowable input date for forecast |
| `target_date` | Forecasts | Origin + 7 × horizon days |
| `horizon` | Forecasts | 1, 2, 4 or 8 weeks |
| `observed` | Forecast/monitor | Actual eligible positivity (%) |
| `prediction` | Forecast | Predicted positivity (%) |
| `lower95`, `upper95` | Forecast | Nominal 95% prediction bounds when generated; missing otherwise |
| `model_id` | Registry/forecast monitoring | Selected model configuration |
| `stat_mae`, `ml_mae` | Corrected comparison | Mean absolute error in percentage points on matched targets |
| `mean_improvement_pp` | Corrected comparison | Statistical MAE minus ML MAE |
| `skill` | Corrected comparison | 1 − ML MAE / statistical MAE (fraction); undefined if benchmark MAE is zero |
| `n`, `ml_wins`, `stat_wins`, `ties` | Corrected comparison | Paired target counts; categories sum to n |
| `reference_p10`, `reference_median`, `reference_p75`, `reference_p90`, `reference_p95` | Monitoring | Seasonal reference quantiles (%) |
| `reference_n`, `reference_seasons` | Monitoring | Reference observations and contributing seasons |
| `reference_mad`, `robust_z` | Monitoring | Scaled MAD and standardized deviation; undefined when MAD is zero |
| `change_1w_pp`, `mean4` | Monitoring | One-week difference (pp), four-week average (%) |
| `activity`, `trend`, `monitoring_flag` | Monitoring | Rule-based labels; unavailable if required data insufficient |
| `prior_mean8`, `change_pct` | Enrollment | Previous eight-week mean and relative percent change |
| `age_days`, `freshness` | Freshness | Days since data date; stale if >21 days |
| `md5` | Provenance | Byte-level file checksum, not proof of scientific validity |

Field availability varies by output; consult the CSV header and generating script. Positivity changes and MAE are percentage points, not relative percentages.

## Supplementary data and exclusions from Git

Script 01 also retrieves supplementary public RSV sources. The 143 MiB wastewater file `data/raw/05_RSV_WASTEWATER.csv` (CDC dataset `45cq-cw4i`) can stay local; it is not needed by the NVSN preprocessing script. Original broad QC reads it; use the NVSN-only QC alternative or restore it for full supplementary QC. A new download may differ from the historical snapshot. Saved `.rds` models can be regenerated by model-fitting scripts and are not required for ordinary viewing of saved report/dashboard results.

Source links: https://data.cdc.gov/d/r229-z6ma and https://data.cdc.gov/d/kipu-qxy8. Preserve exact source bytes and attribution; do not publish institutional data or credentials.
