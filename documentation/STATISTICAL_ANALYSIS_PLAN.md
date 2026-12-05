# Statistical analysis plan and implemented methods

**Project:** Pediatric Respiratory Virus Surveillance & Predictive Analytics  
**Version:** 1.0 | December 2026  
**Status:** Retrospective documentation of completed analyses, not a prospectively registered protocol.

## 1. Objectives and estimands

1. Describe long-term and seasonal variation in weekly respiratory virus positivity by pathogen and pediatric age classification.
2. Estimate model-based differences across descriptive epidemiological periods, and explore whether changes differ by age.
3. Explore temporal associations and structural shifts across pathogens without inferring patient-level coinfection or causation.
4. Compare short-term statistical and machine learning forecasts of all-age weekly positivity at 1, 2, 4 and 8 weeks.
5. Translate results into exploratory seasonal monitoring, reproducible reporting and local interactive visualization.

The outcome is published weekly percent positive, not incidence, hospitalization risk or vaccine effectiveness. The unit is a pathogen–age classification–week record. All analyses are ecological. The independent educational project is not an official CDC product.

## 2. Data and eligibility

CDC NVSN historical positivity (`kipu-qxy8`), October 7, 2017–November 7, 2026; rolling weekly pathogen detections (`r229-z6ma`), November 8, 2025–November 7, 2026. Frozen retrieval: December 1, 2026. Nine pathogen categories, 475 historical weeks and 11 age classifications produce 47,025 records. The rolling dataset has 477 records and 53 unique enrollment weeks.

Primary eligibility: valid positivity in [0,100], nonmissing and not flagged by the CDC footnote indicating fewer than 10 specimens/tests (the script matches the literal phrase `fewer than 10`; consult source footnotes for exact context). Retain flagged and missing records in the complete dataset. Exclude 1,386 missing and 3,496 flagged records, with no overlap, leaving 42,143 records. Never replace missing percentages with zero. Analyze overall, broad and detailed age schemes separately. Enrollment is counted once per week and is not a pathogen testing denominator. No patient-level weights or known binomial denominators are available.

## 3. Quality control and data processing (01–03)

- Preserve source CSVs; inspect date coverage, uniqueness of keys, ranges, missingness, footnotes, weekly enrollment consistency and cross-source overlap.
- Standardize week-ending dates and calendar year/month; retain source MMWR week number. Define July–June analytical seasons (not official CDC seasons).
- Export complete and eligible analysis datasets, audit exclusions and record package/session information and input checksums where implemented.
- The original broad QC script also reads supplementary RSV datasets, including wastewater. The NVSN-specific QC alternative needs only the two core raw files. Preserve the exact frozen NVSN files when reproducing the published results.

## 4. Descriptive and seasonal epidemiology (04–05)

Describe weekly positivity, distributions, age-specific trajectories, moving averages and calendar patterns. Compare complete July–June seasons; boundary seasons are incomplete and not comparable as full seasons. Summaries include mean weekly positivity, peak percentage and timing, and positivity AUC (percentage-point weeks, not cases). Do not weight by enrollment or aggregate overlapping ages. RSV activity onset uses two consecutive eligible weeks at or above 5%; cessation uses two consecutive weeks below 5%. Examine 3% and 10% threshold sensitivity. Missing or incomplete episodes require explicit coverage assessment; do not assert exact onset/cessation if not estimable.

## 5. Generalized additive modeling (06 and 06A)

Fit fractional quasibinomial GAMs with logit link to positivity divided by 100, smooth long-term trends and cyclic seasonal effects. Analyze overall and age-specific series. Evaluate basis adequacy, concurvity, convergence and residual autocorrelation. Working AR(1) BAM fits are sensitivity models, not guarantees of independent errors. Candidate refinement compares A12, A24, A36, A24S18 and B24 using four 13-week temporal development blocks starting January/July 2024/2025; favor simpler models within 5% of minimum RMSE according to the script's selection rule. These are descriptive models, not the forecasting validation in Scripts 11–13. Model-based intervals do not reconstruct missing sampling denominators.

## 6. Interrupted time series (07)

Segmented fractional logit regression with secular time, level/slope changes and annual harmonic seasonality. Primary boundaries: March 7, 2020; July 3, 2021; July 1, 2023. These label disruption, resurgence and recent periods; they are not causal intervention dates. Omit the first boundary for SARS-CoV-2 when pre-boundary data are unavailable. Require at least 26 eligible weeks per modeled segment. Calendar-lag Bartlett HAC covariance uses 8 weeks primarily, 4/12 in sensitivity. Estimate counterfactual contrasts at 0, 26 and 52 weeks in percentage points; primary overall contrasts at 26 weeks use Benjamini–Hochberg adjustment. Examine harmonic, era-season, boundary-date and flag-inclusion sensitivity, including October 7, 2023 for RSV. Interpret residual dependence and model specification uncertainty explicitly.

## 7. Age interaction (08 V1.1)

Compare broad pediatric age groups using age-by-period interaction models with seasonal adjustment. Use global interaction tests and contrasts on the positivity percentage-point scale. Primary Cycle52 specification; evaluate alternative seasonal specification and sensitivity models. Adjust primary global and pairwise families for multiplicity as implemented. Report failed or singular covariance estimates rather than treating them as nonsignificant. Age-group contrasts are ecological comparisons; overall estimates are not independent of component groups.

## 8. Multipathogen associations (09)

Estimate correlations after adjustment for temporal/seasonal structure. Use calendar-aligned paired observations, a 13-week block bootstrap (999 replicates in the primary overall analysis), multiple-testing adjustment, exploratory lag scans and clustering. Preserve missingness and distinguish zero-lag associations from lag-search results. A selected nonzero lag does not establish superiority over zero lag or causality. EV-D68 and RV/EV categories may overlap.

## 9. Change-point analysis (10)

Primary mean-shift detection uses annual Fourier-adjusted signals, optimal dynamic programming, minimum segment length 26 calendar weeks, minimum 80% eligible coverage, and heuristic penalty `3 * log(nobs) * inflation` with autocorrelation adjustment. Assess alternative penalties, segment lengths, harmonics, flags, raw signals, innovation signals, segmentation algorithms and cost functions. Report the first week of each new segment; no calibrated change-point p-values or confidence intervals. Full-history seasonal adjustment is retrospective and not a prospective feature.

## 10. Forecasting and validation (11–13)

See [Model documentation](MODEL_DOCUMENTATION.md). Compare five statistical methods and six ML configurations. Use common rolling-origin targets, development-only selection (2024–2025 targets), and retrospective evaluation at origins in 2026. Direct horizon labels must be observable by training origin; preprocessing and tuning must be training-only. Evaluate MAE, RMSE, relative skill and interval metrics where available. Do not select models using test rankings. Individual win counts are descriptive and corrected in Script 14; overlapping forecast windows invalidate an assumption of independent forecast errors. No prospective validation is claimed.

## 11. Surveillance monitoring (14)

Monitor nine pathogens across overall and three broad age groups. Seasonal reference: preceding five July–June seasons within a circular ±21-day window, at least 20 eligible observations from at least three seasons. Exclude the target season. Compare observed positivity against P10/P50/P75/P90/P95; robust standardized deviation uses scaled MAD (1.4826). Flag elevation above P90 and persistence when consecutive eligible weeks exceed P90. Four-week mean compared with previous four-week mean using a 2 percentage-point threshold. Compare enrollment with prior eight-week mean using ±30% thresholds. Mark snapshot stale at >21 days since latest week. These project-defined rules are exploratory, not clinical outbreak alerts.

## 12. Reporting, interpretation and reproducibility (15–16)

Quarto and Shiny consume saved outputs and validate input provenance. No model fitting at report rendering or dashboard startup. Preserve exact snapshot bytes, script revisions, audit files and final outputs. Show source date and forecast origin, distinguish elapsed targets from future targets, and withhold mismatched results. Report effect sizes and uncertainty alongside adjusted p-values where supported; do not claim clinical significance from statistical significance. No scheduled automation is required.

## 13. Limitations and changes

Unknown testing denominators, selection into surveillance, changing testing/recruitment, historical data revisions, overlapping classifications, residual dependence, model sensitivity, multiplicity and small retrospective forecast samples limit inference. No individual-level risk, co-infection, transmission, causal or vaccine-effectiveness conclusions. This document records implemented choices after analysis; it does not imply preregistration. Exact code and output settings take precedence if discrepancies are found.

**Sources:** [CDC historical NVSN](https://data.cdc.gov/d/kipu-qxy8), [CDC weekly NVSN](https://data.cdc.gov/d/r229-z6ma). Links are recorded from the extraction script; live source terms have not been rechecked.
