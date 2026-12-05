# 11_NVSN_STATISTICAL_FORECASTING_V1_1.R | v1.1
# LEARNING VERSION: focused, sequential, resumable forecasting benchmark.
# Goal: predict future weekly positivity, not explain historical associations.
# Run from the same repository root as Scripts 01-10.
# Stop safely with Esc; completed series are saved as RDS checkpoints.
# Re-source this file to resume. No parallel workers needed.
# Run from the repository root. This is RETROSPECTIVE rolling-origin evaluation.
# IMPORTANT: v1.1 is a new benchmark design, not merely a faster identical fit.
# Compare Script 12 on these same forecast origins, targets, and age groups.
# Install forecast once if needed: install.packages('forecast')
# Never use fitted values, residuals, change points, or selected lags from
# full-history Scripts 06-10 as forecasting inputs. Fit everything anew per origin.

# 01. Packages and settings ------------------------------------------------
required <- c('dplyr','readr','ggplot2','forecast','mgcv')
missing_packages <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing_packages)) stop('Install missing packages: ',paste(missing_packages,collapse=', '))
library(dplyr)
library(readr)
library(ggplot2)

out <- 'output/statistical_forecasting_v1_1'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
fingerprint <- 'output/changepoint/00_INPUT_FINGERPRINT.csv'
stopifnot(file.exists(input),file.exists(fingerprint))
fp <- read_csv(fingerprint,show_col_types=FALSE)
md5 <- unname(tools::md5sum(input))
stopifnot(nrow(fp)==1L,identical(as.character(fp$md5),md5))
write_csv(tibble(input=input,md5=md5),file.path(out,'00_INPUT_FINGERPRINT.csv'))

pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
# Default: all nine viruses, overall pediatric series only.
# Optional: set TRUE to add the three broad age groups for RSV and influenza.
include_age_extension <- FALSE
ages <- if(include_age_extension) c('All','0-11 months','12-59 months','5-17 years') else 'All'
series_plan <- expand.grid(pathogen=pathogens,age_group=ages,stringsAsFactors=FALSE) |>
  as_tibble() |> filter(age_group=='All' | pathogen %in% c('RSV','Influenza'))
horizons <- c(1L,2L,4L,8L)
models <- c('Naive','SeasonalNaive','ETS','ARIMA','GAM')
first_origin <- as.Date('2024-01-06')
holdout_start <- as.Date('2026-01-01')
origin_step_all <- 4L
origin_step_age <- 4L
min_train <- 104L
min_train_coverage <- .80
min_selection_n <- 12L
# Every four weeks is a computational compromise, not a random sample.
# Horizons still refer to actual calendar weeks; keep identical origins in Script 12.
# Weekly origins can be evaluated later for shortlisted models.
# Target dates, not origins, define the split. 2026 was already explored earlier:
# call it a retrospective assessment, not an untouched external test set.
write_csv(tibble(first_origin=first_origin,holdout_start=holdout_start,
                 origin_step_all=origin_step_all,origin_step_age=origin_step_age,
                 min_train=min_train,min_train_coverage=min_train_coverage,
                 min_selection_n=min_selection_n,include_age_extension=include_age_extension,horizons=paste(horizons,collapse=';'),
                 models=paste(models,collapse=';')),file.path(out,'01_SETTINGS.csv'))

# 02. Calendar and eligibility --------------------------------------------
historical <- read_csv(input,show_col_types=FALSE)
stopifnot(nrow(historical)==47025L,!anyNA(historical$small_denominator),
          anyDuplicated(historical[c('week_date','pathogen','age_group')])==0L)
calendar <- seq(min(as.Date(historical$week_date)),max(as.Date(historical$week_date)),by='7 days')
grid <- historical |> semi_join(series_plan,by=c('pathogen','age_group')) |>
  transmute(pathogen,age_group,week_date=as.Date(week_date),
            observed=if_else(small_denominator,NA_real_,as.numeric(positivity))) |>
  arrange(pathogen,age_group,week_date)
stopifnot(length(calendar)==475L,nrow(grid)==475L*nrow(series_plan),
          all(is.na(grid$observed)|between(grid$observed,0,100)))

# 03. Small helpers -------------------------------------------------------
# Annual harmonic phase follows the actual Gregorian calendar (including leap years).
features <- function(dates) {
  yr <- as.integer(format(dates,'%Y'))
  phase <- as.numeric(dates-as.Date(paste0(yr,'-01-01')))/
    as.numeric(as.Date(paste0(yr+1L,'-01-01'))-as.Date(paste0(yr,'-01-01')))
  data.frame(t=as.numeric(dates-min(calendar))/365.25,phase=phase,
             s1=sin(2*pi*phase),c1=cos(2*pi*phase),s2=sin(4*pi*phase),c2=cos(4*pi*phase))
}
clip <- function(x) pmin(100,pmax(0,as.numeric(x)))
# Training-only interpolation for models requiring complete input. It never
# fills evaluation outcomes or leading unavailable SARS-CoV-2 observations.
fill_training <- function(y) {
  ok <- which(is.finite(y))
  approx(ok,y[ok],xout=seq_along(y),method='linear',rule=1)$y
}
forecast_table <- function(pred,lo80=rep(NA_real_,8),hi80=rep(NA_real_,8),
                           lo95=rep(NA_real_,8),hi95=rep(NA_real_,8)) {
  tibble(horizon=horizons,prediction=clip(pred[horizons]),
         lower80=clip(lo80[horizons]),upper80=clip(hi80[horizons]),
         lower95=clip(lo95[horizons]),upper95=clip(hi95[horizons]))
}
from_forecast <- function(f) forecast_table(f$mean,f$lower[,1],f$upper[,1],f$lower[,2],f$upper[,2])

# 04. Fit one model at one forecast origin --------------------------------
# Fixed specifications across pathogens; auto ARIMA orders chosen inside each
# training window. No model can access observations after the origin.
# Seasonal naive uses 52 weeks; GAM uses exact calendar phase.
# Native intervals are model-based, not guaranteed calibrated. GAM and simple
# benchmarks intentionally report no intervals (not confidence intervals).
fit_one <- function(model,y,dates,future_dates) {
  n <- length(y); h <- length(future_dates)
  # Naive: persistence benchmark; all future values equal the last observed week.
  if(model=='Naive') return(forecast_table(rep(tail(y,1),h)))
  # Seasonal naive: use the same approximate week of the previous 52-week cycle.
  # This retains calendar gaps; a missing prior-year observation stays missing.
  if(model=='SeasonalNaive') return(forecast_table(y[n+seq_len(h)-52L]))
  # GAM: smooth secular trend + repeating cyclic seasonal curve.
  # REML estimates smoothness using only training data. Cubic regression splines
  # extrapolate the trend approximately linearly beyond the boundary; beware
  # unstable extrapolation. Gaussian response here predicts percentages directly.
  if(model=='GAM') {
    tr <- features(dates); tr$y <- y
    fit <- mgcv::gam(y~s(t,bs='cr',k=12)+s(phase,bs='cc',k=12),
                     data=tr,method='REML',knots=list(phase=c(0,1)),na.action=na.exclude)
    if(!isTRUE(fit$converged)) stop('GAM did not converge')
    return(forecast_table(predict(fit,newdata=features(future_dates),type='response')))
  }
  yt <- fill_training(y)
  stopifnot(all(is.finite(yt)))
  # ETS: exponential smoothing, recent observations receive more weight.
  # Fixed additive error, no trend, no seasonal state (ANN / simple exponential
  # smoothing). Deliberately lightweight; seasonal naive and GAM cover seasonality.
  # This is not the seasonal AAA specification used in v1.0.
  if(model=='ETS') {
    fit <- forecast::ets(ts(yt,frequency=1),model='ANN')
    return(from_forecast(forecast::forecast(fit,h=h,level=c(80,95))))
  }
  # ARIMA(p,d,q): autoregressive lags, differencing, moving-average errors.
  # Restrict the search to small nonseasonal orders. AICc selection happens
  # inside each origin; this is not tuning on the 2026 assessment outcomes.
  if(model=='ARIMA') {
    fit <- forecast::auto.arima(ts(yt,frequency=1),seasonal=FALSE,
                                stepwise=TRUE,approximation=TRUE,max.p=2,max.q=2,max.d=1,
                                start.p=1,start.q=1,max.order=4,nmodels=15)
    return(from_forecast(forecast::forecast(fit,h=h,level=c(80,95))))
  }
  stop('Unknown model: ',model)
}

# 05. Rolling-origin execution -------------------------------------------
# Only origins with an observed, unflagged current week and adequate history
# are eligible. Use expanding training windows. Every model receives the same
# origin, dates, and target eligibility. Missing targets remain missing.
# A forecast can fail without aborting the entire analysis; keep audit records.
pred_list <- list(); log_list <- list(); origin_list <- list()
# Each series is an independent checkpoint. Cache identity includes the input
# checksum, settings and package versions so incompatible runs cannot mix.
checkpoint_dir <- file.path(out,'checkpoints')
dir.create(checkpoint_dir,recursive=TRUE,showWarnings=FALSE)
# If editing model definitions, bump this version or delete checkpoints.
cache_key <- list(version='1.1',md5=md5,models=models,horizons=horizons,
                  first_origin=first_origin,holdout_start=holdout_start,steps=c(origin_step_all,origin_step_age),
                  min_train=min_train,min_train_coverage=min_train_coverage,
                  package_versions=vapply(required,function(x) as.character(packageVersion(x)),character(1)),
                  R_version=R.version.string)
for(series_i in seq_len(nrow(series_plan))) {
  p <- series_plan$pathogen[series_i]
  a <- series_plan$age_group[series_i]
  checkpoint <- file.path(checkpoint_dir,paste0(gsub('[^A-Za-z0-9]+','_',paste(p,a)),'.rds'))
  cached <- if(file.exists(checkpoint)) tryCatch(readRDS(checkpoint),error=function(e) NULL) else NULL
  if(!is.null(cached) && identical(cached$key,cache_key)) {
    pred_list <- c(pred_list,cached$pred)
    log_list <- c(log_list,cached$log)
    origin_list <- c(origin_list,cached$audit)
    message('Resumed ',series_i,'/',nrow(series_plan),': ',p,' | ',a)
    next
  }
  # Store this series separately; save only when all its origins finish.
  series_pred <- list(); series_log <- list(); series_audit <- list()
  d <- grid |> filter(pathogen==p,age_group==a) |> arrange(week_date)
  stopifnot(identical(d$week_date,calendar))
  step <- if(a=='All') origin_step_all else origin_step_age
  origins <- seq.int(match(first_origin,calendar),length(calendar)-1L,by=step)
  # Also generate a snapshot-end forecast, separately from evaluation.
  origins <- unique(c(origins,length(calendar)))
  for(i in origins) {
    if(match(i,origins) %% 5L == 1L) message(p," | ",a," | origin ",match(i,origins),"/",length(origins))
    origin <- calendar[i]
    y0 <- d$observed[seq_len(i)]
    first <- which(is.finite(y0))[1]
    y <- if(is.na(first)) numeric(0) else y0[seq.int(first,i)]
    dates <- if(is.na(first)) as.Date(character()) else calendar[seq.int(first,i)]
    nobs <- sum(is.finite(y)); coverage <- if(length(y)) nobs/length(y) else 0
    eligible <- length(y)>=min_train && nobs>=min_train && coverage>=min_train_coverage && is.finite(y0[i])
    mode <- if(i==length(calendar)) 'SnapshotFuture' else 'Backtest'
    series_audit[[length(series_audit)+1L]] <- tibble(pathogen=p,age_group=a,origin=origin,
                                                      mode=mode,eligible=eligible,train_calendar_weeks=length(y),train_observed=nobs,
                                                      train_missing=length(y)-nobs,train_coverage=coverage)
    if(!eligible) next
    future_dates <- origin+7*seq_len(max(horizons))
    targets <- d$observed[match(future_dates[horizons],d$week_date)]
    for(m in models) {
      warnings <- character()
      result <- tryCatch(withCallingHandlers(fit_one(m,y,dates,future_dates),
                                             warning=function(w) {warnings <<- c(warnings,conditionMessage(w)); invokeRestart('muffleWarning')}),
                         error=function(e)e)
      ok <- !inherits(result,'error')
      if(!ok) result_table <- forecast_table(rep(NA_real_,8)) else result_table <- result
      n_pred <- sum(is.finite(result_table$prediction))
      series_log[[length(series_log)+1L]] <- tibble(pathogen=p,age_group=a,origin=origin,mode=mode,
                                                    model=m,usable=ok && n_pred>0,n_pred=n_pred,train_missing=length(y)-nobs,
                                                    interpolated_training=if(m %in% c('ETS','ARIMA')) length(y)-nobs else 0L,
                                                    message=if(ok) paste(unique(warnings),collapse='; ') else conditionMessage(result))
      series_pred[[length(series_pred)+1L]] <- result_table |>
        mutate(pathogen=p,age_group=a,origin=origin,model=m,mode=mode,
               target_date=future_dates[horizons],observed=targets,
               split=case_when(mode=='SnapshotFuture'~'SnapshotFuture',
                               target_date>max(calendar)~'BeyondSnapshot',
                               target_date<holdout_start~'Development',TRUE~'Retrospective2026'))
    }
  }
  # Atomic rename within the same folder avoids partially written checkpoints.
  tmp <- paste0(checkpoint,'.tmp')
  saveRDS(list(key=cache_key,pred=series_pred,log=series_log,audit=series_audit),tmp)
  if(!file.rename(tmp,checkpoint)) stop('Cannot save checkpoint: ',checkpoint)
  pred_list <- c(pred_list,series_pred)
  log_list <- c(log_list,series_log)
  origin_list <- c(origin_list,series_audit)
  message('Finished ',series_i,'/',nrow(series_plan),': ',p,' | ',a)
}
fit_log <- bind_rows(log_list)
origin_audit <- bind_rows(origin_list)
forecasts <- bind_rows(pred_list) |> select(pathogen,age_group,origin,target_date,horizon,
                                            model,mode,split,observed,prediction,lower80,upper80,lower95,upper95)
stopifnot(nrow(forecasts)>0,all(forecasts$target_date==forecasts$origin+7*forecasts$horizon),
          anyDuplicated(forecasts[c('pathogen','age_group','origin','horizon','model')])==0L)
write_csv(origin_audit,file.path(out,'02_ORIGIN_AUDIT.csv'))
write_csv(fit_log,file.path(out,'03_FIT_LOG.csv'))
write_csv(forecasts,file.path(out,'04_ALL_FORECASTS.csv'))

# 06. Evaluation coverage and accuracy -----------------------------------
# MAE = mean absolute error in percentage points; RMSE emphasizes large errors.
# Bias = mean forecast minus observed; positive means overprediction.
# Interval coverage measures observed targets within prediction intervals.
# Use matched dates to avoid comparing models on different difficulty levels.
# Common support across ALL five models is the primary comparison. It may
# exclude difficult weeks with missing seasonal-naive values or failed fits.
# Also report available-case results and matched seasonal-naive skill.
backtest <- forecasts |> filter(split %in% c('Development','Retrospective2026'),is.finite(observed))
keys <- c('pathogen','age_group','origin','target_date','horizon','split')
common_keys <- backtest |> group_by(across(all_of(keys))) |>
  summarise(n_models=sum(is.finite(prediction)),.groups='drop') |>
  filter(n_models==length(models)) |> select(all_of(keys))
common <- semi_join(backtest,common_keys,by=keys)
coverage_table <- backtest |> group_by(pathogen,age_group,horizon,split,model) |>
  summarise(eligible_targets=n(),valid_predictions=sum(is.finite(prediction)),
            prediction_coverage=valid_predictions/eligible_targets,.groups='drop')
score <- function(d) {
  d |> filter(is.finite(prediction)) |>
    group_by(pathogen,age_group,horizon,split,model) |>
    summarise(n=n(),mae_pp=mean(abs(prediction-observed)),
              rmse_pp=sqrt(mean((prediction-observed)^2)),bias_pp=mean(prediction-observed),
              n80=sum(is.finite(lower80)&is.finite(upper80)),
              coverage80=if(n80>0) mean(observed>=lower80 & observed<=upper80,na.rm=TRUE) else NA_real_,
              width80=if(n80>0) mean(upper80-lower80,na.rm=TRUE) else NA_real_,
              n95=sum(is.finite(lower95)&is.finite(upper95)),
              coverage95=if(n95>0) mean(observed>=lower95 & observed<=upper95,na.rm=TRUE) else NA_real_,
              width95=if(n95>0) mean(upper95-lower95,na.rm=TRUE) else NA_real_,.groups='drop')
}
metrics_common <- score(common)
metrics_available <- score(backtest)
base <- backtest |> filter(model=='SeasonalNaive',is.finite(prediction)) |>
  select(all_of(keys),baseline=prediction)
skill <- backtest |> filter(is.finite(prediction)) |> inner_join(base,by=keys) |>
  group_by(pathogen,age_group,horizon,split,model) |>
  summarise(n=n(),mae_pp=mean(abs(prediction-observed)),baseline_mae=mean(abs(baseline-observed)),
            mae_skill=if(baseline_mae>0) 1-mae_pp/baseline_mae else NA_real_,.groups='drop')
write_csv(coverage_table,file.path(out,'05_EVALUATION_COVERAGE.csv'))
write_csv(metrics_common,file.path(out,'06_METRICS_COMMON_SUPPORT.csv'))
write_csv(metrics_available,file.path(out,'07_METRICS_AVAILABLE_CASE.csv'))
write_csv(skill,file.path(out,'08_MATCHED_SEASONAL_NAIVE_SKILL.csv'))

# 07. Select using DEVELOPMENT data ONLY ---------------------------------
# Selection minimizes development MAE. Never use 2026 to select a winner.
# Note: origins can cross the year boundary; target date defines the split.
# At retrospective origins we update training with earlier 2026 observations,
# mimicking sequential updates on frozen revised data, not a real-time archive.
# Require enough common-support development targets. MAE is the selection
# criterion; ties favor the earlier simpler model in the declared ordering.
# A selected model is evaluated in 2026, never re-selected using 2026 scores.
selected <- metrics_common |> filter(split=='Development',n>=min_selection_n) |>
  mutate(model_order=match(model,models)) |>
  arrange(pathogen,age_group,horizon,mae_pp,model_order) |>
  group_by(pathogen,age_group,horizon) |> slice_head(n=1) |> ungroup() |>
  select(pathogen,age_group,horizon,model,development_n=n,development_mae=mae_pp)
selection_grid <- merge(series_plan,data.frame(horizon=horizons),by=NULL) |>
  as_tibble() |> left_join(selected,by=c('pathogen','age_group','horizon')) |>
  mutate(status=if_else(is.na(model),'Insufficient common development support','Selected'))
selected_test <- selected |> left_join(metrics_common |> filter(split=='Retrospective2026') |>
                                         select(-split),by=c('pathogen','age_group','horizon','model'))
future_selected <- forecasts |> filter(split=='SnapshotFuture') |>
  inner_join(selected |> select(pathogen,age_group,horizon,model),
             by=c('pathogen','age_group','horizon','model'))
write_csv(selection_grid,file.path(out,'09_DEVELOPMENT_SELECTION.csv'))
write_csv(selected_test,file.path(out,'10_SELECTED_RETROSPECTIVE2026.csv'))
write_csv(forecasts |> filter(split=='SnapshotFuture'),file.path(out,'11_SNAPSHOT_ALL_MODELS.csv'))
write_csv(future_selected,file.path(out,'12_SNAPSHOT_SELECTED_MODELS.csv'))

# 08. Figures -------------------------------------------------------------
# Facet by pathogen, show retrospective scores without selecting on them.
if(nrow(metrics_common)>0) {
  g1 <- metrics_common |> filter(age_group=='All',split=='Retrospective2026') |>
    ggplot(aes(factor(horizon),model,fill=mae_pp))+geom_tile(color='white')+
    geom_text(aes(label=sprintf('%.1f',mae_pp)),size=2.6)+facet_wrap(~pathogen)+
    scale_fill_viridis_c()+labs(x='Horizon (weeks)',y=NULL,fill='MAE (pp)',
                                title='Retrospective 2026 accuracy: common evaluation targets')+theme_minimal()
  ggsave(file.path(out,'11_01_ACCURACY_HEATMAP.png'),g1,width=13,height=9,dpi=300)
}
if(nrow(skill)>0) {
  g2 <- skill |> filter(age_group=='All',split=='Retrospective2026',model!='SeasonalNaive') |>
    ggplot(aes(factor(horizon),model,fill=mae_skill))+geom_tile(color='white')+
    facet_wrap(~pathogen)+scale_fill_gradient2(low='#B2182B',mid='white',high='#2166AC',midpoint=0)+
    labs(x='Horizon (weeks)',y=NULL,fill='MAE skill',title='Matched skill relative to seasonal naive')+theme_minimal()
  ggsave(file.path(out,'11_02_BENCHMARK_SKILL.png'),g2,width=13,height=9,dpi=300)
}
plot_rsv <- backtest |> filter(pathogen=='RSV',age_group=='All',split=='Retrospective2026',horizon==4L) |>
  inner_join(selected |> select(pathogen,age_group,horizon,model),by=c('pathogen','age_group','horizon','model'))
if(nrow(plot_rsv)>0) {
  g3 <- ggplot(plot_rsv,aes(target_date))+geom_ribbon(aes(ymin=lower95,ymax=upper95),fill='#0072B2',alpha=.15,na.rm=TRUE)+
    geom_line(aes(y=observed,color='Observed'))+geom_line(aes(y=prediction,color='Forecast'))+
    scale_color_manual(values=c(Observed='black',Forecast='#0072B2'))+
    labs(x=NULL,y='Positivity (%)',color=NULL,title=paste('RSV four-week forecast:',unique(plot_rsv$model)))+theme_minimal()
  ggsave(file.path(out,'11_03_RSV_BACKTEST.png'),g3,width=11,height=5,dpi=300)
}
if(nrow(future_selected)>0) {
  g4 <- future_selected |> filter(age_group=='All') |>
    ggplot(aes(target_date,prediction))+geom_errorbar(aes(ymin=lower95,ymax=upper95),width=2,na.rm=TRUE)+
    geom_point(aes(color=model),size=2)+facet_wrap(~pathogen,scales='free_y')+
    labs(x=NULL,y='Forecast positivity (%)',color='Selected model',title='Forecasts from frozen surveillance snapshot',
         subtitle='Models may differ by horizon; points need not form one coherent trajectory')+theme_minimal()
  ggsave(file.path(out,'11_04_SNAPSHOT_FORECAST.png'),g4,width=12,height=8,dpi=300)
}
writeLines(c('Retrospective forecasting of aggregate weekly percent positivity, not incidence or case counts.',
             'All adjustments and model fitting occur within each expanding training window.',
             'Latest snapshot week must be eligible for snapshot forecasts; missing targets never imputed. Internal training gaps interpolated only for ETS/ARIMA.',
             'Forecasts and native interval endpoints clipped to 0-100%; evaluate empirical coverage.',
             'ETS uses ANN (simple exponential smoothing); ARIMA order search is restricted, nonseasonal and local to training.',
             'Common-support selection may exclude hard-to-predict weeks; inspect coverage and available-case metrics.',
             '2026 was previously explored; this is retrospective validation, not prospective or external validation.',
             'Frozen revised surveillance values do not reconstruct historical real-time reporting vintages or publication delays.',
             'Forecasts from snapshot end are illustrative, not current surveillance predictions.',
             'Overlapping horizons and serial dependence mean errors are not independent; no naive significance tests.',
             'All origins occur every four weeks; optional age extension includes RSV and influenza only. Do not pool overlapping ages.',
             'Native intervals do not incorporate all model-selection, imputation, or surveillance sampling uncertainty.'),file.path(out,'13_INTERPRETATION_NOTES.txt'))
capture.output(sessionInfo(),file=file.path(out,'14_SESSION_INFO.txt'))
print(fit_log |> count(model,usable),n=Inf)
print(selection_grid |> count(status),n=Inf)
message('Script 11 V1.1 complete. Review ',out,' before interpretation.')
#=========

# 01. Model execution summary

fit_log |>
  count(model, usable) |>
  print(n = Inf)


# 02. Errors and warnings

fit_log |>
  filter(!usable | message != "") |>
  count(model, usable, message, sort = TRUE) |>
  print(n = Inf, width = Inf)


# 03. Selected forecasting models

selection_grid |>
  filter(age_group == "All") |>
  print(n = Inf, width = Inf)


# 04. RSV forecasting performance

metrics_common |>
  filter(
    pathogen == "RSV",
    age_group == "All",
    split == "Retrospective2026"
  ) |>
  arrange(horizon, mae_pp) |>
  print(n = Inf, width = Inf)


# 05. Retrospective validation results

selected_test |>
  filter(age_group == "All") |>
  print(n = Inf, width = Inf)


# 06. Snapshot-end forecasts

future_selected |>
  filter(age_group == "All") |>
  print(n = Inf, width = Inf)











