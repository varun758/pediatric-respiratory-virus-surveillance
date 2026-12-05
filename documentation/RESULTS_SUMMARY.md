# Scientific results summary

Version 1.0 | Completed exploratory analysis | Frozen CDC NVSN snapshot December 1, 2026

## Cohort of aggregate observations

Historical series: 47,025 records across 475 weeks, nine pathogens and 11 age classifications. 42,143 eligible records after 1,386 missing and 3,496 flagged observations. Overall 4,144, broad 12,251, detailed 25,748 eligible. These are not individual patients. Latest week November 7, 2026; rolling series 477 records and 53 enrollment weeks.

## Seasonal patterns (04–05)

Selected reported RSV overall complete-season results:

| July–June season | Peak positivity (%) | Mean weekly positivity (%) | AUC (pp-weeks) |
|---|---:|---:|---:|
| 2018–19 | 42.0 | 13.9 | 718 |
| 2019–20 | 48.2 | 13.8 | 715 |
| 2020–21 | 20.3 | 1.91 | 89.4 |
| 2021–22 | 46.6 | 15.9 | 800 |
| 2022–23 | 45.2 | 13.7 | 703 |
| 2023–24 | 40.8 | 11.1 | 584 |
| 2024–25 | 35.3 | 10.2 | 530 |
| 2025–26 | 25.6 | 9.01 | 466 |

A marked disruption in 2020–21 and subsequent resurgence are visible. Boundary seasons 2017–18 and 2026–27 are incomplete. AUC describes weekly positivity over time, not infection counts. The descriptive recent decline is not a causal estimate of vaccination or prevention effects.

## Advanced epidemiology (06–10)

- GAM: reported 90 converged initial fits and 404 usable refinement fits; nonlinear trends and seasonality differ by pathogen. Working AR(1) models reduce some lag-one residual correlation; higher-lag dependence persists for some series.
- ITS: reported 8 of 26 primary overall 26-week contrasts with BH-adjusted p < 0.05. RSV disruption contrast −9.28 pp; recent-era contrast +12.4 pp (95% CI −7.99 to 32.8, q=0.433). Sensitivity to seasonal specification and boundary choices precludes causal interpretation.
- Age interactions: 72 of 73 converged fits usable; one singular covariance. Reported 11/25 global primary tests and 24/75 pairwise contrasts with adjusted p < 0.05. RSV disruption contrast for infants vs 5–17 years −18.7 pp (95% CI −28.7 to −8.65; q=0.00243). Recent RSV age contrasts are not robust across specifications.
- Multipathogen: 9 of 36 primary overall adjusted correlations significant after BH correction; examples RSV–RV/EV −0.338, HCOV–SARS-CoV-2 −0.332, EV-D68–RV/EV +0.280. Category overlap and ecological design preclude viral interference or coinfection conclusions.
- Change points: six primary shifts, all age-specific; no primary overall or RSV shifts. Lower penalty produced 62 changes, higher penalty zero. Specification sensitivity is substantial; no calibrated inferential claim.

Refer to the corresponding saved output directories for full tables, uncertainty and sensitivity results. These selected values are from the reported development runs, not an independent rerun for this document.

## Forecast comparison (11–13)

Five statistical and six ML configurations. Reported 1,710 successful statistical tasks and 8,208 successful ML tasks. Development-selected strategies compared on matched eligible targets at 2026 origins. ML lower MAE in 24/36 pathogen–horizon comparisons, average relative skill ~10.03% (unweighted); six of nine pathogens at each horizon. See [model documentation](MODEL_DOCUMENTATION.md) for metrics and design.

| RSV horizon | Statistical MAE (pp) | ML MAE (pp) |
|---|---:|---:|
| 1 week | 2.87 | 2.83 |
| 2 weeks | 2.52 | 2.62 |
| 4 weeks | 3.02 | 4.21 |
| 8 weeks | 3.49 | 4.34 |

This illustrates why statistical benchmarks remain essential. Each matched comparison has 10–11 evaluation targets. No prospective validation or significance claim. Script 14 corrects individual forecast win counts without changing aggregate MAE conclusions.

## Surveillance monitoring (14)

All 36 series were eligible and had adequate seasonal references. Eleven exceeded P90; six showed persistent elevation. Overall findings for week ending November 7, 2026:

| Pathogen | Observed (%) | Historical P90 (%) | Activity | Four-week trend |
|---|---:|---:|---|---|
| Adenovirus | 6.57 | 6.62 | Above typical | Stable |
| EV-D68 | 9.38 | 3.49 | Very elevated | Decreasing |
| HCOV | 3.65 | 3.12 | Elevated | Stable |
| HMPV | 5.11 | 5.44 | Above typical | Stable |
| Influenza | 11.70 | 18.60 | Above typical | Increasing |
| PIV | 7.66 | 12.20 | Typical | Stable |
| RSV | 8.76 | 39.60 | Typical | Stable |
| RV/EV | 43.10 | 41.70 | Very elevated | Decreasing |
| SARS-CoV-2 | 2.55 | 3.50 | Typical | Stable |

EV-D68 exceeded P90 in all four monitored age classifications. RSV rose 2.47 pp week-over-week but remained below historical seasonal median (17.6%). Enrollment 386, 31.7% above preceding 8-week mean. Eleven flags are not independent outbreaks. Snapshot was 26 days old at the Dec 3 report render, exceeding the 21-day project threshold. All observations and matched predictions must be labeled historical, not live.

## Reporting and software deliverables (15–16)

Quarto generated a standalone HTML report on December 3, 2026. Shiny was launched locally on macOS and the user reported completing UI fixes. Public hosting and comprehensive independent app testing have not been performed. No scheduled GitHub Actions workflow is necessary for the frozen research portfolio.

## Conclusion

The project demonstrates reproducible public-data engineering, statistical epidemiology, comparative prediction and research communication. It identifies descriptive temporal patterns and variable ML value, not validated clinical decisions or causal effects. Report exact frozen dates, eligibility, uncertainty and sensitivity when presenting results. See the original output tables and [implemented analysis plan](STATISTICAL_ANALYSIS_PLAN.md) for details.
