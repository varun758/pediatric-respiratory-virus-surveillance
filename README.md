# Pediatric Respiratory Virus Surveillance & Predictive Analytics

An independent, reproducible R research portfolio using publicly available CDC New Vaccine Surveillance Network (NVSN) aggregate data to investigate pediatric respiratory virus circulation, seasonal dynamics, temporal associations and short-term positivity forecasting.

**Status:** Completed retrospective analysis and locally tested Shiny dashboard | **Frozen data snapshot:** December 1, 2026 | **Latest surveillance week:** November 7, 2026

> This is an independent educational and research portfolio, not an official CDC surveillance product, clinical decision tool or live warning system. No institutional EHR, REDCap or patient-level data are used.

## Dashboard preview

The screenshots show the frozen historical snapshot, not live surveillance. See the [dashboard screenshot gallery](screenshots/) for all uploaded views.

### Overview

![Dashboard overview](screenshots/01_Dashboard_Overview.png)

### Forecasting

![Forecasting dashboard](screenshots/04_Forecasting.png)

### Model performance

![Model performance](screenshots/05_Model_Performance.png)

## Technical documentation

- [Statistical analysis plan](documentation/STATISTICAL_ANALYSIS_PLAN.md)
- [Data dictionary](documentation/DATA_DICTIONARY.md)
- [Model documentation](documentation/MODEL_DOCUMENTATION.md)
- [Scientific results summary](documentation/RESULTS_SUMMARY.md)

## Research objectives

1. Characterize long-term and seasonal patterns across nine respiratory virus categories and pediatric age groups.
2. Examine changes across predefined epidemiological periods and explore age-specific differences and temporal associations.
3. Compare statistical and machine learning approaches for predicting weekly positivity at 1-, 2-, 4- and 8-week horizons.
4. Translate reproducible analyses into seasonal monitoring indicators, a Quarto report and an interactive Shiny dashboard.

## Data sources and analytical population

| Public CDC dataset | Coverage in frozen snapshot | Records |
|---|---|---:|
| [NVSN weekly pathogen detections](https://data.cdc.gov/d/r229-z6ma) | Nov 8, 2025–Nov 7, 2026 | 477 |
| [NVSN historical positivity](https://data.cdc.gov/d/kipu-qxy8) | Oct 7, 2017–Nov 7, 2026 | 47,025 |

Historical data contain 475 weeks, nine pathogen categories and eleven age classifications. The rolling weekly dataset contains 53 weeks and nine pathogen categories; enrollment is stored once per week. Script 01 also retrieves supplementary public RSV datasets; the core analytical pipeline uses the two NVSN datasets above.

**Pathogens:** Adenovirus, EV-D68, seasonal human coronaviruses (HCOV), human metapneumovirus (HMPV), influenza, parainfluenza virus (PIV), respiratory syncytial virus (RSV), rhinovirus/enterovirus (RV/EV) and SARS-CoV-2.

**Age classifications:** overall (`All`); broad groups (0–11 months, 12–59 months, 5–17 years); detailed groups (0–2, 3–5, 6–11, 12–23, 24–59 months, 5–11 and 12–17 years). These classifications overlap and are analyzed separately, never pooled together.

After excluding 1,386 missing historical positivity observations and 3,496 small-denominator flagged observations (nonoverlapping exclusions), 42,143 historical series-week records were eligible: 4,144 overall, 12,251 broad age and 25,748 detailed age records. These are aggregate observations, **not patient counts**.

## Analytical workflow

| Script | Purpose | Methods |
|---|---|---|
| 01 | Public API extraction | CDC Socrata API; raw CSV preservation |
| 02 | Data QC | Dates, uniqueness, completeness, ranges and cross-source agreement |
| 03 | Preprocessing | Standardized dates, seasons, age schemes and exclusion rules |
| 04 | Exploratory analysis | Positivity distributions, trends and age comparisons |
| 05 | Seasonality | July–June seasons, peaks, mean positivity, AUC and RSV activity episodes |
| 06 / 06A | Generalized additive models | Fractional quasibinomial models, nonlinear trends, cyclic seasonality, working AR(1) sensitivity and temporal model refinement |
| 07 | Interrupted time series | Segmented fractional regression, calendar-lag HAC uncertainty and sensitivity analyses |
| 08 | Age interactions | Global interaction tests, contrasts in percentage points, multiple-testing correction |
| 09 | Multipathogen associations | Adjusted correlations, block bootstrap, lag exploration and clustering |
| 10 | Change points | Penalized dynamic programming and specification sensitivity |
| 11 | Statistical forecasting | Naive, seasonal naive, ETS, restricted ARIMA and GAM |
| 12 | Machine learning forecasting | Elastic net, random forest and XGBoost; univariate and multipathogen feature sets |
| 13 | Comparative validation | Matched rolling-origin evaluation, development-selected models, MAE/RMSE and available interval metrics |
| 14 | Surveillance monitoring | Seasonal percentiles, robust deviations, four-week trends, persistence, enrollment and freshness |
| 15 | Automated reporting | On-demand reproducible Quarto HTML report |
| 16 | Interactive dashboard | Shiny, reactive filtering, plots, tables and downloads |

No scheduled GitHub Actions or automatic data refresh is required. The project intentionally preserves a fixed historical snapshot for reproducibility.

## Selected results

### Surveillance snapshot — November 7, 2026

All 36 overall/broad-age pathogen series had eligible observations and sufficient historical reference data. Eleven exceeded the seasonal 90th percentile; six were persistent elevations. These are overlapping series, not independent outbreaks.

| Pathogen (all ages) | Observed positivity | Historical P90 | Activity |
|---|---:|---:|---|
| EV-D68 | 9.38% | 3.49% | Very elevated |
| HCOV | 3.65% | 3.12% | Elevated |
| RV/EV | 43.07% | 41.69% | Very elevated |
| RSV | 8.76% | 39.62% | Typical |
| Influenza | 11.68% | 18.63% | Above typical |

EV-D68 exceeded its reference P90 in all four monitoring age classifications. RSV increased 2.47 percentage points week over week but remained below its seasonal median. Weekly enrollment was 386, 31.7% above its preceding eight-week mean. All 477 comparable rolling/historical overlapping values agreed in the generated report.

The report rendered on December 3, 2026, when observations were 26 days old, beyond the project-defined 21-day freshness threshold. These findings are historical, not current conditions.

### Statistical vs. machine learning forecasting

Five statistical methods and six ML configurations were compared across nine overall pathogen series. Model selection used development targets in 2024–2025; the final retrospective comparison restricted evaluation origins to 2026 and matched common eligible targets. Direct horizon models used only training outcomes available by the origin.

| Horizon | Pathogens with lower ML MAE | Mean MAE improvement (pp) | Mean relative ML skill |
|---|---:|---:|---:|
| 1 week | 6/9 | 0.162 | 9.53% |
| 2 weeks | 6/9 | 0.437 | 12.41% |
| 4 weeks | 6/9 | 0.063 | 6.88% |
| 8 weeks | 6/9 | 0.256 | 11.28% |

Development-selected ML strategies achieved lower retrospective MAE in 24/36 pathogen–horizon comparisons. Mean relative skill across the 36 comparisons was approximately 10.0% (unweighted). The gain was not universal: for RSV, ML had lower MAE only at one week, while statistical models performed better at two, four and eight weeks. Each comparison had only 10–11 matched evaluation targets; results are descriptive, not proof of prospective superiority.

The provisional deployment registry is selected using development results, not by choosing retrospective winners. Individual forecast win counts were corrected in Script 14; aggregate MAE conclusions were unchanged.

## Report and dashboard

- Quarto report: [NVSN_SURVEILLANCE_REPORT.html](output/reporting/NVSN_SURVEILLANCE_REPORT.html) (download and open locally; HTML is not necessarily rendered directly by GitHub).
- Quarto source: [NVSN_SURVEILLANCE_REPORT.qmd](reports/NVSN_SURVEILLANCE_REPORT.qmd).
- Shiny source: [app.R](app/app.R).
- Dashboard tabs: overview, historical trends, seasonality, monitoring, statistical modeling, forecasts, model performance, enrollment, reports/QC and about.

The Shiny app displays saved outputs; it does not call CDC APIs or fit models at startup. It checks dataset fingerprints and labels stale data. The dashed forecast line is a visual connection between separate horizon predictions, not a full weekly trajectory. Missing ML prediction intervals are not fabricated.

## Repository layout

```text
pediatric-respiratory-virus-surveillance/
├── README.md
├── scripts/                    # final numbered R scripts (01–16, including 06A)
├── data/
│   ├── raw/
│   └── processed/
├── models/                     # fitted RDS objects generated locally; not distributed
├── output/
│   ├── qc/
│   ├── tables/
│   ├── figures/
│   ├── comparative_validation/
│   ├── surveillance_monitoring/
│   └── reporting/
├── reports/
│   └── NVSN_SURVEILLANCE_REPORT.qmd
├── documentation/
│   ├── STATISTICAL_ANALYSIS_PLAN.md
│   ├── DATA_DICTIONARY.md
│   ├── MODEL_DOCUMENTATION.md
│   └── RESULTS_SUMMARY.md
├── screenshots/
├── .gitignore
├── LICENSE
└── app/
    └── app.R
```

Other method-specific output subdirectories are created by their scripts. The local development folder is not required to have the same name as the GitHub repository.

## Reproduce the analysis locally

**Quick start:** To view the existing report or run the dashboard, use the saved outputs and follow the installation instructions and steps 5–6 below. No model refitting is needed. Large fitted RDS files and supplementary RSV raw files are intentionally omitted; use the focused NVSN QC script for the frozen snapshot. A complete rerun regenerates model files and may take substantial time.

### 1. Install prerequisites

Install [R](https://cran.r-project.org/), optionally [RStudio](https://posit.co/download/rstudio-desktop/), and [Quarto](https://quarto.org/docs/get-started/). Development was performed on macOS; a recorded GAM session used R 4.6.0. Exact package versions are available in saved session information where provided.

```r
packages <- c("httr2", "jsonlite", "readr", "dplyr", "ggplot2", "tibble",
              "mgcv", "forecast", "glmnet", "ranger", "xgboost",
              "knitr", "rmarkdown", "shiny", "DT")
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) install.packages(missing)
```

### 2. Open the repository root in RStudio

```r
getwd()
stopifnot(dir.exists("data"), dir.exists("scripts"))
```

Use the repository root that contains `scripts`, `data`, `output`, `reports` and `app`. Keep this as the working directory while sourcing scripts. Do not hard-code a personal machine path in shared code.

### 3. Choose a reproduction mode

**Frozen snapshot (recommended):** preserve the original raw CSVs, processed datasets, output fingerprints and saved results. If those files are included in the repository, skip Script 01. To reproduce the calculations, execute Scripts 02–14 in order using the frozen raw NVSN files. To simply view the saved results, skip directly to reporting or Shiny. Exact byte-level fingerprint checks may require retaining the original CSV files rather than resaving them in Excel.

**Fresh data (optional, not the published analysis):** run Script 01 then rerun the complete downstream pipeline. CDC rolling datasets and historical revisions may differ from the frozen snapshot. The scripts use snapshot-specific validation and evaluation settings; review these before applying them to newer data. Do not overwrite the published frozen snapshot. Forecasting and GAM refinement may be computationally intensive.

### 4. Run scripts in order

Use the final validated versions, not both original and revised scripts. Run `list.files("scripts")` and confirm the filenames below match the uploaded files before executing. The published repository has not yet been independently tested from a fresh clone.

```r
# Run only for fresh data: source("scripts/01_CDC_API_DATA_EXTRACTION.R")
source("scripts/02_NVSN_DATA_QUALITY_CONTROL.R")
source("scripts/03_NVSN_DATA_PREPROCESSING.R")
source("scripts/04_NVSN_EXPLORATORY_ANALYSIS.R")
source("scripts/05_NVSN_SEASONALITY_ANALYSIS_V2.R")
source("scripts/06_NVSN_GAM_MODELING_V2_1.R")
source("scripts/06A_NVSN_GAM_MODEL_REFINEMENT.R")
source("scripts/07_NVSN_INTERRUPTED_TIME_SERIES.R")
source("scripts/08_NVSN_AGE_INTERACTION_ANALYSIS_V1_1.R")
source("scripts/09_NVSN_MULTIPATHOGEN_ANALYSIS_V1_1.R")
source("scripts/10_NVSN_CHANGEPOINT_ANALYSIS.R")
source("scripts/11_NVSN_STATISTICAL_FORECASTING_V1_1.R")
source("scripts/12_NVSN_MACHINE_LEARNING_FORECASTING.R")
source("scripts/13_NVSN_COMPARATIVE_MODEL_VALIDATION.R")
source("scripts/14_NVSN_SURVEILLANCE_MONITORING_V1_1.R")
```

### 5. Generate the report on demand

With saved Script 14 outputs and the companion QMD in `reports/`:

```r
source("scripts/15_NVSN_AUTOMATED_REPORTING_V1_1.R")
```

The script writes HTML, a render log, a manifest and a QC CSV under `output/reporting/`. A successful local render was completed on December 3, 2026.

### 6. Launch Shiny

```r
stopifnot(file.exists("app/app.R"))
shiny::runApp("app", host = "127.0.0.1", launch.browser = TRUE)
```

The app has been launched locally on macOS. The final local UI includes corrections to the summary-card HTML tag and forecast plotting layer. No public Shiny server is claimed. GitHub hosts source files; a separate R hosting service would be needed for a live public Shiny application.

## Statistical interpretation and limitations

- NVSN positivity is an aggregate surveillance measure, not population incidence, prevalence, severity or individual infection risk. Pathogen-specific testing denominators are unavailable in these extracts; weekly enrollment is not a substitute.
- Missing and small-denominator flagged observations are excluded rather than treated as zero. Age classifications overlap, and EV-D68 and RV/EV categories can overlap conceptually.
- Fractional regression and GAMs model proportions without known binomial denominators; uncertainty is model-based. Serial correlation, changing surveillance practices and sampling variability limit inference.
- ITS boundaries are descriptive epidemiological periods, not randomized interventions. No causal or vaccine-effectiveness claims are made.
- Multipathogen associations and change points are ecological and exploratory, with sensitivity to specifications. They do not demonstrate individual coinfection or viral interference.
- Forecast evaluation is retrospective, with few matched targets, overlapping forecast horizons and possible historical data revisions. The original publication vintages are not reconstructed. No prospective validation or clinical alert calibration is claimed.
- Monitoring thresholds (including P90 and 21-day freshness) are project-defined exploratory rules, not official CDC thresholds.

## Reproducibility and data governance

Raw and processed public-data snapshots, versioned scripts, input checksums, QC outputs, model evaluation tables and session information support reproducibility. Preserve matching artifacts and review all files before publication. Exclude credentials, personal machine paths, institutional research data and unnecessary cache files. See [LICENSE](LICENSE) for the repository’s MIT software license. Third-party CDC datasets remain subject to their source terms; the software license does not relicense those data.

## Acknowledgments and citation

Data are provided by the CDC New Vaccine Surveillance Network and participating surveillance sites through CDC's public data portal. Cite the two dataset landing pages above and document the retrieval date (December 1, 2026) when reusing this analysis. The interpretations, methodology and software in this independent portfolio are not endorsed by CDC.
