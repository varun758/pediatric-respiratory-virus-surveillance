# Forecasting model documentation

Version 1.0 | Retrospective research model card | December 2026

## Intended use

Forecast aggregate all-age NVSN weekly positivity separately for nine pathogen categories, at 1, 2, 4 and 8 weeks. The population is the aggregate surveillance sample, not individual children. The model registry is provisional and intended for educational comparison, not clinical decisions or live warnings.

## Inputs and targets

`data/processed/NVSN_HISTORICAL_COMPLETE.csv`; use the `All` series and eligible positivity, with calendar-aligned missing weeks. Target is positivity (%) at origin + 7 × horizon days. Training labels must be available by the forecast origin. No patient-level data or testing denominators are used. Forecasts are clipped to the valid 0–100% range. The frozen historical extract is not a reconstruction of data vintages originally available at each origin; revisions could influence retrospective results.

## Statistical candidates (11 V1.1)

| Candidate | Method |
|---|---|
| Naive | Most recent eligible observation |
| SeasonalNaive | Seasonal lag benchmark (52 weeks) |
| ETS | Restricted exponential smoothing, ETS(A,N,N) |
| ARIMA | Restricted autoregressive integrated moving average |
| GAM | Smooth nonlinear trend and annual seasonal structure |

Use shared rolling-origin design (origins spaced four weeks apart), minimum history and candidate-specific checks as implemented. See `output/statistical_forecasting_v1_1/04_ALL_FORECASTS.csv` and fit log. Prediction intervals are available only for methods that generate them; nominal coverage is not evidence of calibrated uncertainty.

## ML candidates (12)

Each algorithm has univariate and multipathogen feature configurations, yielding six candidates.

| Algorithm | Implemented settings |
|---|---|
| Elastic net | alpha 0.5; 15 lambda values from 10 to 0.01; chronological internal validation with horizon-aware training separation |
| Random forest | 150 trees, minimum node size 8 |
| XGBoost | depth 2, 80 boosting rounds, eta 0.05, single-threaded fit |

Seed 2026, modest fixed complexity deliberately chosen for limited weekly data. Minimum training labels 104 and selection minimum 12. RF/XGB settings are fixed rather than tuned on evaluation targets. Target-series features include lags 0, 1, 2, 3, 4, 8, 12 and 52, trailing mean/SD, changes and seasonal Fourier terms. Multipathogen adds other series at lags 0, 1, 4 and 8. Lag zero is observed at the origin, never target date. Feature imputation uses training information only. Direct models are separately fitted per horizon; missing target labels excluded. No synthetic prediction intervals for ML.

## Comparison design (13)

Reuse Script 11 origin/target plan in Script 12. Verify historical and benchmark checksums. Compare 11 candidate configurations on common eligible target support, not differing available-case samples. Lock statistical, ML and overall selection on 2024–2025 development targets; final retrospective evaluation restricts origins to January 1, 2026 or later. Snapshot predictions originate November 7, 2026. Evaluation has 11 matched targets per pathogen at 1/2/4 weeks, 10 at 8 weeks. The 2026 retrospective rankings are descriptive only; do not use them to select deployment models.

MAE = mean absolute error in percentage points. RMSE = square root of mean squared error in pp. Relative ML skill = 1 − ML MAE / statistical MAE; undefined at zero comparator MAE. Positive skill favors ML. Report interval coverage, width and interval score only where bounds exist. Paired individual wins compare absolute errors; average error magnitude can disagree with frequency of wins. Script 14 corrects Script 13's individual win-count aggregation; use `output/surveillance_monitoring/10_SCRIPT13_PAIRED_CORRECTED.csv` for these counts. Do not read the old win-count column as correct. MAE results remain unchanged.

## Performance summary

| Horizon | ML lower MAE | Mean relative ML skill | Mean MAE gain (pp) |
|---|---:|---:|---:|
| 1 week | 6/9 | 9.53% | 0.162 |
| 2 weeks | 6/9 | 12.4% | 0.437 |
| 4 weeks | 6/9 | 6.88% | 0.063 |
| 8 weeks | 6/9 | 11.3% | 0.256 |

Overall: 24/36 comparisons favor ML, unweighted mean relative skill approximately 10.03%. These are descriptive gains, not a statistical test or prospective superiority claim. RSV favors statistical methods at 2/4/8 weeks; ML advantage at 1 week is small. Multipathogen features improved 44/108 matched algorithm–pathogen–horizon comparisons in the reported analysis; extra features do not consistently help.

## Artifacts

- `output/statistical_forecasting_v1_1/04_ALL_FORECASTS.csv`
- `output/machine_learning/03_ALL_FORECASTS.csv`
- `output/comparative_validation/05_METRICS_COMMON.csv`, `09_LOCKED_SELECTION.csv`, `10_SELECTED_RETROSPECTIVE2026.csv`, `12_PAIRED_ERRORS.csv`, `15_INCREMENTAL_MULTIPATHOGEN.csv`, `16_INTERVAL_METRICS.csv`, `17_MODEL_REGISTRY.csv`, `18_SNAPSHOT_SELECTED_FORECASTS.csv`.
- `output/surveillance_monitoring/08_FORECAST_MONITORING.csv`, `09_FORECAST_STATUS.csv`, `10_SCRIPT13_PAIRED_CORRECTED.csv`.

Keep fingerprints, fit logs and session files beside results. Saved model RDS objects and computational checkpoints can remain local; fits can be regenerated. Report/dashboard consume saved results without fitting. The registry is not a serialized executable model service. No scheduled refresh or public deployment is intended.

## Known limitations

Small evaluation samples, dependent/overlapping horizons, unknown denominator precision, surveillance selection, revision-vintage bias, possible category overlap and changing seasonal regimes. No independent prospective test or uncertainty calibration for ML. Historical data and forecasts may be stale. Display origin date and distinguish future targets from elapsed ones; do not connect predictions as though intermediate weekly estimates were actually produced. Any dashed connector is purely visual. Revalidation is required before applying these methods to a new snapshot or operational use.
