# ============================================================
# 14_NVSN_SURVEILLANCE_MONITORING.R | v1.0
# Personal GitHub project: pediatric respiratory virus surveillance
# Run from repository root after Script 13. No model refitting or API calls.
# Exploratory monitoring only; not clinical alerts or incidence estimates.
# ============================================================

# 01. Packages and configurable monitoring rules -------------------------
library(dplyr)
library(readr)
library(ggplot2)

input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
weekly_file <- 'data/processed/NVSN_WEEKLY_PATHOGENS.csv'
enroll_file <- 'data/processed/NVSN_WEEKLY_ENROLLMENT.csv'
comparison <- 'output/comparative_validation'
out <- 'output/surveillance_monitoring'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
fig <- file.path(out,'figures')
dir.create(fig, showWarnings=FALSE)
run_date <- Sys.Date() # Actual execution date, not latest observation date.
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
ages <- c('All','0-11 months','12-59 months','5-17 years')
reference_years <- 5L
season_window_days <- 21 # +/- 3 weeks on circular annual calendar
min_reference_n <- 20L
min_reference_seasons <- 3L
stale_days <- 21L # Project-defined reporting lag, not CDC standard
trend_pp <- 2 # Absolute percentage-point change, not percent change
recent_weeks <- 26L
stopifnot(all(file.exists(c(input,weekly_file,enroll_file))))
md5 <- function(x) unname(tools::md5sum(x))
write_csv(tibble(file=c(input,weekly_file,enroll_file),md5=tools::md5sum(c(input,weekly_file,enroll_file)) |> unname()),file.path(out,'00_INPUT_FINGERPRINT.csv'))
write_csv(tibble(setting=c('run_date','reference_years','season_window_days','min_reference_n','min_reference_seasons','stale_days','trend_pp','recent_weeks'),value=as.character(c(as.character(run_date),reference_years,season_window_days,min_reference_n,min_reference_seasons,stale_days,trend_pp,recent_weeks))),file.path(out,'01_SETTINGS.csv'))

# 02. Read and validate processed surveillance data ----------------------
hist <- read_csv(input,show_col_types=FALSE) |> mutate(week_date=as.Date(week_date)) |> filter(age_group %in% ages)
weekly <- read_csv(weekly_file,show_col_types=FALSE) |> mutate(week_date=as.Date(week_date))
enrollment <- read_csv(enroll_file,show_col_types=FALSE) |> mutate(week_date=as.Date(week_date)) |> arrange(week_date)
stopifnot(!anyNA(hist$week_date),!anyNA(weekly$week_date),!anyNA(enrollment$week_date),
          setequal(hist$pathogen,pathogens),setequal(hist$age_group,ages),
          setequal(weekly$pathogen,pathogens),
          anyDuplicated(hist[c('week_date','pathogen','age_group')])==0L,
          anyDuplicated(weekly[c('week_date','pathogen')])==0L,
          anyDuplicated(enrollment$week_date)==0L,
          all(is.na(hist$positivity)|between(hist$positivity,0,100)),
          all(is.na(weekly$positivity)|between(weekly$positivity,0,100)),
          all(is.finite(enrollment$enrollment)&enrollment$enrollment>=0),
          all(format(hist$week_date,'%u')=='6'),all(format(weekly$week_date,'%u')=='6'),
          all(format(enrollment$week_date,'%u')=='6'))
latest <- max(hist$week_date)
stopifnot(latest<=run_date,max(weekly$week_date)<=run_date,max(enrollment$week_date)<=run_date)
# Use a common reporting week, NOT the last nonmissing value for each virus.
# An absent or suppressed observation is not a zero and must not be carried forward.
calendar <- seq(min(hist$week_date),latest,by='7 days')
freshness <- tibble(source=c('Historical positivity','Rolling weekly positivity','Weekly enrollment'),
                    latest_week=c(latest,max(weekly$week_date),max(enrollment$week_date))) |>
  mutate(run_date=run_date,age_days=as.integer(run_date-latest_week),
         freshness=if_else(age_days>stale_days,'Stale snapshot','Within configured lag'))
write_csv(freshness,file.path(out,'02_DATA_FRESHNESS.csv'))
# Cross-source comparison is diagnostic only: do not silently combine series.
source_qc <- inner_join(hist |> filter(age_group=='All') |> select(week_date,pathogen,historical=positivity),
                        weekly |> select(week_date,pathogen,weekly=positivity),by=c('week_date','pathogen')) |>
  mutate(difference_pp=weekly-historical)
write_csv(source_qc,file.path(out,'03_SOURCE_COMPARISON.csv'))

# 03. Calendar features and rolling windows -----------------------------
# Fraction of calendar year, accounting for leap years. Circular distance
# allows December and January to be neighbors. This is not MMWR week matching.
phase <- function(x) {
  yr <- as.integer(format(x,'%Y'))
  start <- as.Date(paste0(yr,'-01-01'))
  end <- as.Date(paste0(yr+1L,'-01-01'))
  as.numeric(x-start)/as.numeric(end-start)
}
season_id <- function(x) as.integer(format(x,'%Y'))-as.integer(format(x,'%m')<'07')
# Strict rolling mean requires every week; partial windows remain missing.
rolling_mean <- function(x,k) {
  result <- rep(NA_real_,length(x))
  if(length(x)>=k) for(i in seq.int(k,length(x))) {
    z <- x[seq.int(i-k+1L,i)]
    if(all(is.finite(z))) result[i] <- mean(z)
  }
  result
}
lag_k <- function(x,k) c(rep(NA_real_,min(k,length(x))),head(x,max(0,length(x)-k)))

# 04. Seasonal reference and monitoring metrics -------------------------
# Compare each week with the same annual phase in prior July-June seasons.
# Exclude the entire current season to avoid using its rising activity to
# define its own threshold. Prior five seasons may include disruptions.
# Percentiles are empirical ranks of weekly positivity, NOT probabilities
# of an outbreak. Weeks are correlated; no independence-based p-values.
# Robust z = (current - historical median)/(1.4826 * raw MAD).
# If MAD=0, z is undefined. Never divide by an arbitrary tiny constant.
monitor_list <- list()
for(p in pathogens) {
  for(a in ages) {
    d <- tibble(week_date=calendar) |>
      left_join(hist |> filter(pathogen==p,age_group==a) |> select(week_date,positivity,small_denominator),by='week_date') |>
      mutate(pathogen=p,age_group=a,
             eligible=is.finite(positivity)&!is.na(small_denominator)&!small_denominator,
             observed=if_else(eligible,positivity,NA_real_),
             data_status=case_when(is.na(small_denominator)~'Missing row or flag',small_denominator~'Small denominator',!is.finite(positivity)~'Missing positivity',TRUE~'Eligible'),
             season_start=season_id(week_date),annual_phase=phase(week_date),
             change_1w_pp=observed-lag_k(observed,1L),change_4w_pp=observed-lag_k(observed,4L),
             mean4=rolling_mean(observed,4L),prior_mean4=lag_k(mean4,4L),
             trend_change_pp=mean4-prior_mean4)
    d$reference_n <- 0L; d$reference_seasons <- 0L
    d$reference_median <- d$reference_p10 <- d$reference_p75 <- d$reference_p90 <- d$reference_p95 <- d$reference_mad <- NA_real_
    # Compute historical thresholds only for the displayed monitoring period.
    for(i in which(d$week_date>=latest-7*(recent_weeks-1L))) {
      delta <- abs(d$annual_phase-d$annual_phase[i])
      distance <- pmin(delta,1-delta)*365.2425
      ix <- which(d$eligible & d$season_start<d$season_start[i] &
                    d$season_start>=d$season_start[i]-reference_years & distance<=season_window_days)
      d$reference_n[i] <- length(ix)
      d$reference_seasons[i] <- length(unique(d$season_start[ix]))
      if(length(ix)<min_reference_n || d$reference_seasons[i]<min_reference_seasons) next
      ref <- d$observed[ix]
      q <- quantile(ref,c(.10,.50,.75,.90,.95),names=FALSE,type=7)
      d$reference_p10[i] <- q[1]; d$reference_median[i] <- q[2]; d$reference_p75[i] <- q[3]
      d$reference_p90[i] <- q[4]; d$reference_p95[i] <- q[5]
      d$reference_mad[i] <- mad(ref,constant=1.4826)
    }
    d <- d |> mutate(robust_z=if_else(is.finite(reference_mad)&reference_mad>0,(observed-reference_median)/reference_mad,NA_real_),
                     activity=case_when(!eligible~'Unavailable',is.na(reference_p90)~'Insufficient reference',
                                        observed>reference_p95~'Very elevated',observed>reference_p90~'Elevated',
                                        observed>reference_p75~'Above typical',observed<reference_p10~'Below typical',TRUE~'Typical'),
                     trend=case_when(is.na(trend_change_pp)~'Unavailable',trend_change_pp>=trend_pp~'Increasing',
                                     trend_change_pp<= -trend_pp~'Decreasing',TRUE~'Stable'),
                     high_week=eligible & !is.na(reference_p90) & observed>reference_p90,
                     persistent_high=high_week & coalesce(lag(high_week),FALSE),
                     monitoring_flag=case_when(!eligible~'Data unavailable',is.na(reference_p90)~'Reference unavailable',
                                               persistent_high~'Persistent elevation',high_week & trend=='Increasing'~'Elevated and increasing',
                                               high_week~'Elevated',TRUE~'No elevation flag'))
monitor_list[[length(monitor_list)+1L]] <- d |> filter(week_date>=latest-7*(recent_weeks-1L))
message('Monitoring: ',p,' | ',a)
  }
}
monitor_history <- bind_rows(monitor_list)
monitor_latest <- monitor_history |> filter(week_date==latest) |> mutate(snapshot_age_days=as.integer(run_date-week_date),snapshot_stale=snapshot_age_days>stale_days)
# Historical flags remain visible even when data are stale; never label them live.
alerts <- monitor_latest |> filter(monitoring_flag %in% c('Persistent elevation','Elevated and increasing','Elevated')) |>
  mutate(alert_scope=if_else(snapshot_stale,'Historical snapshot only','Exploratory snapshot flag'))
write_csv(monitor_history,file.path(out,'04_MONITORING_HISTORY.csv'))
write_csv(monitor_latest,file.path(out,'05_LATEST_MONITORING.csv'))
write_csv(alerts,file.path(out,'06_EXPLORATORY_FLAGS.csv'))

# 05. Enrollment monitoring ---------------------------------------------
# Enrollment is repeated in the pathogen file. Use the unique weekly file.
# It is NOT a pathogen-specific test denominator. No pooled positivity.
# Compare current week against the preceding eight calendar weeks only.
e <- tibble(week_date=seq(min(enrollment$week_date),max(enrollment$week_date),by='7 days')) |>
  left_join(enrollment |> select(week_date,enrollment),by='week_date') |>
  mutate(prior_mean8=lag_k(rolling_mean(enrollment,8L),1L),
         change_pct=if_else(prior_mean8>0,100*(enrollment/prior_mean8-1),NA_real_),
         enrollment_flag=case_when(is.na(change_pct)~'Unavailable',change_pct<= -30~'Below recent enrollment',change_pct>=30~'Above recent enrollment',TRUE~'Within recent range'))
write_csv(e,file.path(out,'07_ENROLLMENT_MONITORING.csv'))

# 06. Forecast integration and provenance -------------------------------
# Only attach Script 13 forecasts if the historical input fingerprint matches.
# Never relabel old predictions as new forecasts following a CDC refresh.
# Targets before today are not future forecasts even if absent in the snapshot.
fpfile <- file.path(comparison,'00_INPUT_FINGERPRINT.csv')
fcastfile <- file.path(comparison,'18_SNAPSHOT_SELECTED_FORECASTS.csv')
regfile <- file.path(comparison,'17_MODEL_REGISTRY.csv')
forecast_status <- 'Unavailable: missing Script 13 output'
forecast_monitor <- tibble(pathogen=character(),age_group=character(),origin=as.Date(character()),target_date=as.Date(character()),horizon=double(),model_id=character(),prediction=double(),lower80=double(),upper80=double(),lower95=double(),upper95=double(),target_status=character())
if(all(file.exists(c(fpfile,fcastfile,regfile)))) {
  fp <- read_csv(fpfile,show_col_types=FALSE)
  if(nrow(fp)==1L && isTRUE(fp$md5==md5(input))) {
    f <- read_csv(fcastfile,show_col_types=FALSE) |> mutate(origin=as.Date(origin),target_date=as.Date(target_date))
    reg <- read_csv(regfile,show_col_types=FALSE)
    stopifnot(anyDuplicated(f[c('pathogen','age_group','horizon')])==0L,
              all(f$target_date==f$origin+7*f$horizon),all(f$origin==latest),
              all(is.na(f$prediction)|between(f$prediction,0,100)),
              nrow(anti_join(f,reg,by=c('pathogen','age_group','horizon','model_id')))==0L)
    forecast_monitor <- f |> select(pathogen,age_group,origin,target_date,horizon,model_id,prediction,lower80,upper80,lower95,upper95) |>
      mutate(target_status=case_when(target_date<run_date~'Elapsed target; outcome not in snapshot',target_date==run_date~'Target today',TRUE~'Future target as of run date'),
             origin_age_days=as.integer(run_date-origin),snapshot_stale=origin_age_days>stale_days)
    forecast_status <- if(nrow(f)==0L) 'No forecast rows' else if(as.integer(run_date-latest)>stale_days) 'Matched historical snapshot; stale origin' else 'Matched snapshot; provisional forecasts'
  } else forecast_status <- 'Unavailable: historical data fingerprint changed; refresh forecasting pipeline separately'
}
write_csv(forecast_monitor,file.path(out,'08_FORECAST_MONITORING.csv'))
write_csv(tibble(status=forecast_status,run_date=run_date),file.path(out,'09_FORECAST_STATUS.csv'))

# 07. Script 13 QC correction (no changes to original outputs) -----------
# dplyr summarise evaluates sequentially. Script 13 overwrote improvement_pp
# with its mean before counting wins. Count individual wins FIRST.
paired_file <- file.path(comparison,'12_PAIRED_ERRORS.csv')
paired_corrected <- tibble()
comparison_qc <- tibble(check=character(),status=character())
if(file.exists(paired_file) && file.exists(fpfile) && isTRUE(read_csv(fpfile,show_col_types=FALSE)$md5==md5(input))) {
  pe <- read_csv(paired_file,show_col_types=FALSE)
  stopifnot(all(is.finite(pe$improvement_pp)),all(abs(pe$improvement_pp-(pe$stat_error-pe$ml_error))<1e-8))
  paired_corrected <- pe |> group_by(pathogen,age_group,horizon,stat_model,ml_model) |>
    summarise(n=n(),ml_wins=sum(improvement_pp>1e-10),stat_wins=sum(improvement_pp< -1e-10),ties=sum(abs(improvement_pp)<=1e-10),
              stat_mae=mean(stat_error),ml_mae=mean(ml_error),mean_improvement_pp=mean(improvement_pp),.groups='drop') |>
    mutate(skill=if_else(stat_mae>0,1-ml_mae/stat_mae,NA_real_),ml_better_mae=mean_improvement_pp>0)
  stopifnot(all(paired_corrected$n==paired_corrected$ml_wins+paired_corrected$stat_wins+paired_corrected$ties))
  write_csv(paired_corrected,file.path(out,'10_SCRIPT13_PAIRED_CORRECTED.csv'))
  comparison_qc <- bind_rows(comparison_qc,tibble(check='Individual forecast win counts',status='Recomputed from paired errors'))
  for(nm in c('02_EXCLUSION_AUDIT.csv','16_INTERVAL_METRICS.csv')) {
    path <- file.path(comparison,nm)
    if(file.exists(path)) {
      qc <- read_csv(path,show_col_types=FALSE)
      if(nm=='16_INTERVAL_METRICS.csv') stopifnot(all(between(qc$coverage,0,1)),all(qc$n_interval>0),all(qc$mean_width_pp>=0),all(qc$mean_interval_score>=qc$mean_width_pp-1e-8))
      write_csv(qc,file.path(out,paste0('QC_SCRIPT13_',nm)))
      comparison_qc <- bind_rows(comparison_qc,tibble(check=nm,status='Copied for review; interval ranges checked where applicable'))
    } else comparison_qc <- bind_rows(comparison_qc,tibble(check=nm,status='Missing'))
  }
} else comparison_qc <- tibble(check='Script 13 QC',status='Skipped: missing or different historical snapshot')
write_csv(comparison_qc,file.path(out,'11_SCRIPT13_QC_STATUS.csv'))

# 08. Figures: snapshot dates appear in titles ---------------------------
all_recent <- monitor_history |> filter(age_group=='All')
p1 <- ggplot(all_recent,aes(week_date))+
  geom_ribbon(aes(ymin=reference_p10,ymax=reference_p90),fill='#B9D7E8',alpha=.65)+
  geom_line(aes(y=reference_median),colour='#64748B',linetype=2)+
  geom_line(aes(y=observed),colour='#0072B2',linewidth=.7)+
  facet_wrap(~pathogen,scales='free_y',ncol=3)+
  labs(title=paste('Respiratory virus monitoring | snapshot',latest),subtitle='Blue: observed; band: historical 10th–90th percentiles; dashed: median',x=NULL,y='Positivity (%)')+theme_bw(base_size=11)
ggsave(file.path(fig,'14_01_SEASONAL_MONITORING.png'),p1,width=12,height=8,dpi=300)
p2 <- ggplot(monitor_latest,aes(age_group,pathogen,fill=activity))+geom_tile(colour='white')+
  scale_fill_manual(values=c('Very elevated'='#A63603','Elevated'='#E6550D','Above typical'='#FDAE6B','Typical'='#D9E5EC','Below typical'='#6BAED6','Unavailable'='#BDBDBD','Insufficient reference'='#F0F0F0'))+
  labs(title=paste('Activity relative to historical reference |',latest),x=NULL,y=NULL,fill='Activity')+theme_minimal(base_size=11)+theme(legend.position='bottom')
ggsave(file.path(fig,'14_02_ACTIVITY_HEATMAP.png'),p2,width=11,height=6,dpi=300)
p3 <- ggplot(e,aes(week_date))+geom_line(aes(y=enrollment),colour='#0072B2')+geom_line(aes(y=prior_mean8),linetype=2,colour='#D55E00')+
  labs(title='Weekly NVSN enrollment',subtitle='Dashed: preceding eight-week mean',x=NULL,y='Enrolled participants')+theme_bw()
ggsave(file.path(fig,'14_03_ENROLLMENT.png'),p3,width=10,height=5,dpi=300)
if(nrow(forecast_monitor)>0L) {
  p4 <- ggplot(forecast_monitor,aes(target_date,prediction))+geom_point(colour='#0072B2',size=2)+
    geom_errorbar(aes(ymin=lower95,ymax=upper95),width=2,na.rm=TRUE)+facet_wrap(~pathogen,scales='free_y',ncol=3)+
    labs(title=paste('Provisional forecasts from',latest),subtitle='Independent horizon models; intervals only where available. Not live observations.',x=NULL,y='Predicted positivity (%)')+theme_bw()
  ggsave(file.path(fig,'14_04_SNAPSHOT_FORECASTS.png'),p4,width=12,height=8,dpi=300)
} else if(file.exists(file.path(fig,'14_04_SNAPSHOT_FORECASTS.png'))) unlink(file.path(fig,'14_04_SNAPSHOT_FORECASTS.png'))

# 09. Final QC and reproducibility --------------------------------------
stopifnot(nrow(monitor_latest)==length(pathogens)*length(ages),
          anyDuplicated(monitor_latest[c('pathogen','age_group')])==0L,
          all(is.na(monitor_latest$observed[!monitor_latest$eligible])),
          all(is.na(monitor_history$reference_p90)|monitor_history$reference_p90<=monitor_history$reference_p95))
qc_summary <- tibble(metric=c('Latest series','Eligible latest observations','Missing or flagged latest observations','Insufficient reference among eligible','Exploratory flags','Forecast rows','Source overlap rows'),
                     value=c(nrow(monitor_latest),sum(monitor_latest$eligible),sum(!monitor_latest$eligible),sum(monitor_latest$eligible & is.na(monitor_latest$reference_p90)),nrow(alerts),nrow(forecast_monitor),nrow(source_qc)))
write_csv(qc_summary,file.path(out,'12_QC_SUMMARY.csv'))
writeLines(c('Monitoring rules are exploratory, not CDC or clinical thresholds.',
             'Reference: up to five prior July-June seasons, circular +/-21 days, >=20 observations and >=3 seasons. Current season excluded.',
             'Empirical percentiles are not confidence intervals. Pandemic shifts and sampling variation affect reference.',
             'Historical positivity is the primary source; weekly source differences are diagnostic.',
             'Missing/flagged values are excluded; strict rolling windows preserve calendar gaps.',
             'Trend uses current four-week mean minus previous nonoverlapping four-week mean; +/-2 pp is a heuristic.',
             'Persistent elevation requires two consecutive eligible weeks above their own P90.',
             'Enrollment is not a testing denominator; +/-30% is a heuristic against previous eight weeks.',
             'Stale snapshots cannot be described as live alerts. Forecasts are provisional and may have elapsed targets.',
             'No prediction intervals are fabricated for point-only models. Forecast horizons may use different models.',
             'No inference on individual risk, incidence, viral interference or clinical decisions.'),file.path(out,'13_INTERPRETATION_NOTES.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'14_SESSION_INFO.txt'))
print(qc_summary,n=Inf)
print(freshness,n=Inf)
print(monitor_latest |> filter(age_group=='All') |> select(pathogen,week_date,observed,mean4,reference_p90,activity,trend,monitoring_flag),n=Inf,width=Inf)
message('Forecast status: ',forecast_status)
message('Script 14 completed: ',out)
#--------------
# Validation
# 01. Overall quality control
print(qc_summary, n = Inf)

# 02. Data freshness
print(freshness, n = Inf)

# 03. Current snapshot for all nine pathogens

monitor_latest |>
  filter(age_group == "All") |>
  select(
    pathogen,
    week_date,
    observed,
    change_1w_pp,
    mean4,
    reference_median,
    reference_p90,
    robust_z,
    activity,
    trend,
    monitoring_flag
  ) |>
  print(n = Inf, width = Inf)


# 04. Activity distribution by age group

monitor_latest |>
  count(age_group, activity) |>
  print(n = Inf)


# 05. Exploratory surveillance flags

alerts |>
  select(
    pathogen,
    age_group,
    observed,
    reference_p90,
    trend,
    monitoring_flag,
    alert_scope
  ) |>
  print(n = Inf, width = Inf)


# 06. Enrollment monitoring

tail(e, 10)


# 07. Forecast availability

print(forecast_status)


# 08. Script 13 corrected comparisons

print(paired_corrected, n = Inf, width = Inf)


# 09. Previous script QC

print(comparison_qc, n = Inf)

