# ============================================================
# 06A_NVSN_GAM_MODEL_REFINEMENT.R | Version 1.0
# NVSN ARI: all nine pathogens, overall and three broad age groups
# Run from repository root AFTER successful Script 06 V2.1.
# Does not modify Scripts 01-06, their outputs or raw/processed data.
# Exploratory model development, NOT final inference or forecasting.
# ============================================================
library(dplyr)
library(readr)
library(ggplot2)
library(mgcv)
set.seed(2026)

# 01. INPUT AND VALIDATION ------------------------------------
out <- 'output/gam_refinement'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create('models', showWarnings=FALSE)
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
qc <- read_csv('output/qc/18_QC_DIAGNOSTICS.csv', show_col_types=FALSE)
previous_log <- read_csv('output/qc/28_GAM_MODEL_LOG.csv', show_col_types=FALSE)
stopifnot(nrow(qc)==12L, all(qc$count==0), nrow(previous_log)==90L,
          all(previous_log$fitted & previous_log$converged))
historical <- read_csv(input, show_col_types=FALSE)
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
ages <- c('0-11 months','12-59 months','5-17 years')
periods <- c('Pre-pandemic','Disruption','Resurgence','Recent')
stopifnot(nrow(historical)==47025L, setequal(unique(historical$pathogen),pathogens),
          !anyNA(historical$week_date), !anyNA(historical$small_denominator),
          anyDuplicated(historical[c('week_date','pathogen','age_group')])==0,
          all(is.na(historical$positivity) | between(historical$positivity,0,100)))
origin <- min(as.Date(historical$week_date))
grid <- historical |>
  filter(age_group %in% c('All',ages)) |>
  mutate(week_date=as.Date(week_date),
         yr=as.integer(format(week_date,'%Y')),
         jan1=as.Date(paste0(yr,'-01-01')),
         next_jan1=as.Date(paste0(yr+1L,'-01-01')),
         phase=as.numeric(week_date-jan1)/as.numeric(next_jan1-jan1),
         time=as.numeric(week_date-origin)/7,
         proportion=positivity/100,
         era=factor(case_when(week_date < as.Date('2020-03-01') ~ periods[1],
                             week_date < as.Date('2021-07-01') ~ periods[2],
                             week_date < as.Date('2023-07-01') ~ periods[3],
                             TRUE ~ periods[4]), levels=periods),
         eligible=!is.na(proportion) & !small_denominator) |>
  arrange(pathogen,age_group,time)
stopifnot(sum(grid$eligible)==16395L, all(grid$time==floor(grid$time)),
          all(as.POSIXlt(grid$week_date)$wday==6L))
# Verify against the fingerprint recorded by Script 06, if available.
fingerprint <- unname(tools::md5sum(input))
old_fp <- read_csv('output/qc/27_GAM_INPUT_FINGERPRINT.csv',show_col_types=FALSE)
stopifnot(nrow(old_fp)==1L, identical(as.character(old_fp$md5),fingerprint))
write_csv(tibble(input=input,md5=fingerprint,origin=origin),file.path(out,'00_INPUT_FINGERPRINT.csv'))

# 02. CANDIDATE MEAN STRUCTURES -------------------------------
# Vary one aspect at a time; avoid a large search over spline settings.
# Era-specific shape: include era intercepts and separate cyclic smooths.
# Era boundaries are descriptive, NOT exact intervention dates.
# No pre-pandemic SARS-CoV-2 values are imputed.
specs <- tibble(model=c('A12','A24','A36','A24S18','B24'),
                k_time=c(12L,24L,36L,24L,24L),
                k_season=c(12L,12L,12L,18L,12L),
                era_specific=c(FALSE,FALSE,FALSE,FALSE,TRUE),
                complexity=c(1L,2L,4L,3L,5L))
write_csv(specs,file.path(out,'01_CANDIDATE_SPECIFICATIONS.csv'))
# Four nonoverlapping 13-week assessment blocks; 2026 not used to
# rank mean structures. Earlier observations only in each training set.
# These are retrospective development checks, not untouched validation.
folds <- tibble(fold=1:4, start=as.Date(c('2024-01-06','2024-07-06',
                                         '2025-01-04','2025-07-05'))) |>
  mutate(end=start+12L*7L)
n_folds <- nrow(folds)
write_csv(folds,file.path(out,'02_DEVELOPMENT_BLOCKS.csv'))

# 03. REUSABLE HELPERS ---------------------------------------
# Small helpers prevent repeated code for nine pathogens and age groups.
# Every fit is logged, including failures and warnings.
log_env <- new.env(parent=emptyenv()); log_env$rows <- list()
make_formula <- function(spec) {
  seasonal <- if(spec$era_specific) {
    sprintf('era + s(phase,by=era,bs="cc",k=%d)',spec$k_season)
  } else sprintf('s(phase,bs="cc",k=%d)',spec$k_season)
  as.formula(sprintf('proportion ~ s(time,k=%d) + %s',spec$k_time,seasonal))
}
fit_safe <- function(dat, spec, stage, rho=0, bam_fit=FALSE) {
  dat <- droplevels(as.data.frame(dat))
  notes <- character()
  ans <- tryCatch(withCallingHandlers({
    stopifnot(nrow(dat)>50L, all(diff(dat$time)>0), abs(rho)<1)
    if(spec$era_specific) {
      # Ensure each observed era has enough distinct phase values.
      stopifnot(nlevels(dat$era)>=2L,
                all(tapply(dat$phase,dat$era,function(x) length(unique(x)))>spec$k_season))
    }
    form <- make_formula(spec)
    if(bam_fit) {
      flags <- c(TRUE,diff(dat$time)!=1)
      # Evaluated vector avoids the scoping bug corrected in Script 06.
      do.call(mgcv::bam,list(formula=form,data=dat,family=quasibinomial(),
              method='fREML',discrete=TRUE,rho=rho,AR.start=flags,
              knots=list(phase=c(0,1))))
    } else {
      mgcv::gam(form,data=dat,family=quasibinomial(),method='REML',
                knots=list(phase=c(0,1)))
    }
  },warning=function(w){notes <<- c(notes,conditionMessage(w)); invokeRestart('muffleWarning')}),
  error=function(e){notes <<- c(notes,conditionMessage(e)); NULL})
  good <- !is.null(ans) && isTRUE(ans$converged) && all(is.finite(coef(ans)))
  log_env$rows[[length(log_env$rows)+1L]] <- tibble(
    pathogen=as.character(dat$pathogen[1]), age_group=as.character(dat$age_group[1]),
    stage=stage, model=spec$model, rho=rho, n=nrow(dat), fitted=!is.null(ans),
    usable=good, message=paste(unique(notes),collapse=' | '))
  if(!good) return(NULL)
  ans
}
# Calendar-aligned ACF; optionally restrict to same continuous segment.
# This avoids comparing across an excluded week for working residuals.
calendar_acf <- function(r,t,lag,segment) {
  idx <- match(t-lag,t)
  prior <- r[idx]
  ok <- is.finite(r) & is.finite(prior) & !is.na(idx) & segment==segment[idx]
  ok[is.na(ok)] <- FALSE
  if(sum(ok)<3L || sd(r[ok])==0 || sd(prior[ok])==0) return(NA_real_)
  cor(r[ok],prior[ok])
}
# Same Pearson-residual definition for all candidate fits. For AR fits,
# also export mgcv standardized working residuals; do not equate the two.
acf_table <- function(fit,dat,label,rho=0) {
  seg <- cumsum(c(TRUE,diff(dat$time)!=1))
  pearson <- as.numeric(residuals(fit,type='pearson'))
  tab <- tibble(lag=1:12, residual_type='Pearson',
    correlation=vapply(1:12,function(j) calendar_acf(pearson,dat$time,j,seg),numeric(1)))
  if(rho!=0 && length(fit$std.rsd)==nrow(dat)) {
    tab <- bind_rows(tab,tibble(lag=1:12,residual_type='Standardized working',
      correlation=vapply(1:12,function(j) calendar_acf(fit$std.rsd,dat$time,j,seg),numeric(1))))
  }
  tab |> mutate(pathogen=dat$pathogen[1],age_group=dat$age_group[1],model=label,rho=rho)
}
fit_summary <- function(fit,dat,label,rho=0) {
  e <- 100*(dat$proportion-fitted(fit)); sm <- summary(fit)
  tibble(pathogen=dat$pathogen[1],age_group=dat$age_group[1],model=label,rho=rho,
         n=nrow(dat),edf=sum(fit$edf),deviance_explained=sm$dev.expl,
         mae_pp=mean(abs(e)),rmse_pp=sqrt(mean(e^2)))
}
predict_safe <- function(fit,dat,stage) {
  if(is.null(fit)) return(NULL)
  notes <- character()
  result <- tryCatch(withCallingHandlers({
    z <- as.numeric(predict(fit,newdata=dat,type='response'))
    if(length(z)!=nrow(dat) || any(!is.finite(z))) stop('Invalid predictions')
    z
  },warning=function(w){notes <<- c(notes,conditionMessage(w)); invokeRestart('muffleWarning')}),
  error=function(e){notes <<- c(notes,conditionMessage(e)); NULL})
  if(is.null(result) || length(notes)) log_env$rows[[length(log_env$rows)+1L]] <- tibble(
    pathogen=as.character(dat$pathogen[1]),age_group=as.character(dat$age_group[1]),
    stage=stage,model='prediction',rho=NA_real_,n=nrow(dat),fitted=NA,usable=!is.null(result),
    message=paste(unique(notes),collapse=' | '))
  result
}
# Diagnostic p-values from k.check are NOT formal significance tests.
diagnostics <- function(fit,dat,label,rho=0) {
  kc <- tryCatch(mgcv::k.check(fit,n.rep=200),error=function(e) NULL)
  cv <- tryCatch(mgcv::concurvity(fit,full=TRUE),error=function(e) NULL)
  list(basis=if(is.null(kc)) tibble() else tibble(pathogen=dat$pathogen[1],
       age_group=dat$age_group[1],model=label,rho=rho,term=rownames(kc),
       k_prime=kc[,1],edf=kc[,2],k_index=kc[,3],diagnostic_p=kc[,4]),
       concurvity=if(is.null(cv)) tibble() else tibble(pathogen=dat$pathogen[1],
       age_group=dat$age_group[1],model=label,rho=rho,term=colnames(cv),
       worst=cv['worst',],observed=cv['observed',],estimate=cv['estimate',]))
}

# 04. BLOCKED DEVELOPMENT ASSESSMENT: OVERALL ONLY ------------
# Candidate scores computed on identical eligible target dates.
# An incomplete candidate cannot win by dropping difficult blocks.
cv_rows <- list(); full_rows <- list(); full_acf <- list(); full_basis <- list()
full_cv <- list(); full_predictions <- list()
for(p in pathogens) {
  cat('\nMean structure:',p,'\n')
  dat <- grid |> filter(pathogen==p,age_group=='All',eligible) |> arrange(time)
  for(j in seq_len(nrow(specs))) {
    spec <- specs[j,]
    key <- paste(p,spec$model,sep='|')
    for(i in seq_len(nrow(folds))) {
      train <- dat |> filter(week_date<folds$start[i])
      test <- dat |> filter(between(week_date,folds$start[i],folds$end[i]))
      if(nrow(test)==0L) next
      fit <- fit_safe(train,spec,paste0('development_',i))
      pred <- predict_safe(fit,test,paste0('development_prediction_',i,'_',spec$model))
      cv_rows[[paste(key,i,sep='|')]] <- tibble(pathogen=p,model=spec$model,
          fold=i,week_date=test$week_date,observed_pct=100*test$proportion,
          fitted_pct=if(is.null(pred)) rep(NA_real_,nrow(test)) else 100*pred)
    }
    # Full historical fits are for descriptive diagnostics only, not ranking.
    fit <- fit_safe(dat,spec,'historical_candidate')
    if(is.null(fit)) next
    full_rows[[key]] <- fit_summary(fit,dat,spec$model)
    full_acf[[key]] <- acf_table(fit,dat,spec$model)
    dg <- diagnostics(fit,dat,spec$model)
    full_basis[[key]] <- dg$basis; full_cv[[key]] <- dg$concurvity
    full_predictions[[key]] <- dat |> transmute(pathogen,age_group,week_date,
         segment=cumsum(c(TRUE,diff(time)!=1)),model=spec$model,
         observed_pct=100*proportion,fitted_pct=100*as.numeric(fitted(fit)))
  }
}
cv_predictions <- bind_rows(cv_rows)
cv_scores <- cv_predictions |> group_by(pathogen,model) |>
  summarise(folds=n_distinct(fold),targets=n(),predicted=sum(is.finite(fitted_pct)),
            mae_pp=if(all(is.finite(fitted_pct))) mean(abs(observed_pct-fitted_pct)) else NA_real_,
            rmse_pp=if(all(is.finite(fitted_pct))) sqrt(mean((observed_pct-fitted_pct)^2)) else NA_real_,
            .groups='drop') |> left_join(specs,by='model')
full_fit <- bind_rows(full_rows)
# Selection rule: simplest candidate within 5% of best complete-block RMSE,
# among candidates that also successfully fitted full data.
# This is a pragmatic development rule, NOT a statistical significance test.
selection <- cv_scores |> filter(folds==n_folds,targets==predicted,is.finite(rmse_pp)) |>
  semi_join(full_fit,by=c('pathogen','model')) |> group_by(pathogen) |>
  mutate(best_rmse=min(rmse_pp),within_tolerance=rmse_pp<=1.05*best_rmse) |>
  filter(within_tolerance) |> arrange(complexity,rmse_pp,.by_group=TRUE) |>
  slice_head(n=1) |> ungroup()
write_csv(cv_predictions,file.path(out,'03_BLOCKED_PREDICTIONS.csv'))
write_csv(cv_scores,file.path(out,'04_BLOCKED_MODEL_SCORES.csv'))
write_csv(full_fit,file.path(out,'05_HISTORICAL_MEAN_FIT.csv'))
write_csv(bind_rows(full_acf),file.path(out,'06_MEAN_RESIDUAL_ACF.csv'))
write_csv(bind_rows(full_basis),file.path(out,'07_MEAN_BASIS_CHECKS.csv'))
write_csv(bind_rows(full_cv),file.path(out,'08_MEAN_CONCURVITY.csv'))
write_csv(selection,file.path(out,'09_PROVISIONAL_MEAN_SELECTION.csv'))
write_csv(bind_rows(full_predictions),file.path(out,'10_MEAN_SENSITIVITY_CURVES.csv'))
write_csv(bind_rows(log_env$rows),file.path(out,'19_FIT_LOG.csv'))
if(!setequal(selection$pathogen,pathogens)) stop('No eligible mean candidate for one or more pathogens; inspect 04 and 19.')
print(selection,n=Inf,width=Inf)

# 05. CORRELATION SENSITIVITY: OVERALL AND BROAD AGE GROUPS ----
# Fit each age separately: no false independence assumption between
# overlapping All and age strata. Within-age AR resets at missing weeks.
# The selected overall mean structure is reused as a sensitivity design
# for ages, not claimed optimal for age strata.
# rho candidates: 0, half the reference estimate, reference estimate,
# reference +/- 0.15, bounded to [-0.95,0.95]. No automatic AR winner.
# Non-Gaussian BAM AR is an approximate working-residual method.
ar_rows <- list(); ar_acf <- list(); ar_basis <- list(); ar_cv <- list()
ar_predictions <- list(); rho_rows <- list(); age_models <- list()
for(p in pathogens) {
  spec <- specs |> filter(model==selection$model[match(p,selection$pathogen)])
  for(a in c('All',ages)) {
    cat('Correlation sensitivity:',p,'|',a,'\n')
    dat <- grid |> filter(pathogen==p,age_group==a,eligible) |> arrange(time)
    key <- paste(p,a,sep='|')
    base <- fit_safe(dat,spec,'correlation_reference',rho=0,bam_fit=TRUE)
    if(is.null(base)) next
    seg <- cumsum(c(TRUE,diff(dat$time)!=1))
    rho_raw <- calendar_acf(as.numeric(residuals(base,type='pearson')),dat$time,1L,seg)
    rho_ref <- if(is.finite(rho_raw)) max(-0.95,min(0.95,rho_raw)) else NA_real_
    rho_rows[[key]] <- tibble(pathogen=p,age_group=a,mean_model=spec$model,
          rho_raw=rho_raw,rho_reference=rho_ref,eligible_weeks=nrow(dat),segments=max(seg))
    rho_values <- if(is.finite(rho_ref)) sort(unique(round(pmax(-0.95,pmin(0.95,
                       c(0,rho_ref/2,rho_ref,rho_ref-0.15,rho_ref+0.15))),4))) else 0
    # Always retain exact reference rho (rounding only other grid points).
    if(is.finite(rho_ref)) {
      rho_values <- sort(unique(c(rho_values[abs(rho_values-rho_ref)>0.00005 | rho_values==0],rho_ref)))
    }
    fits <- list()
    for(rho in rho_values) {
      label <- if(rho==0) 'BAM_independent' else if(isTRUE(all.equal(rho,rho_ref))) 'BAM_AR_reference' else 'BAM_AR_candidate'
      id <- paste(key,format(rho,digits=12),sep='|')
      fit <- if(rho==0) base else fit_safe(dat,spec,'correlation_sensitivity',rho=rho,bam_fit=TRUE)
      if(is.null(fit)) next
      fits[[id]] <- fit
      ar_rows[[id]] <- fit_summary(fit,dat,label,rho) |> mutate(mean_model=spec$model)
      ar_acf[[id]] <- acf_table(fit,dat,label,rho)
      if(label %in% c('BAM_independent','BAM_AR_reference')) {
        dg <- diagnostics(fit,dat,label,rho)
        ar_basis[[id]] <- dg$basis; ar_cv[[id]] <- dg$concurvity
      }
      # Conditional historical pointwise intervals from working model.
      # These do not include rho or model-selection uncertainty, nor
      # cross-age covariance. They are not validated inferential intervals.
      z <- tryCatch(predict(fit,newdata=dat,type='link',se.fit=TRUE),error=function(e) {
        log_env$rows[[length(log_env$rows)+1L]] <- tibble(pathogen=p,age_group=a,
          stage='interval_prediction',model=label,rho=rho,n=nrow(dat),fitted=NA,
          usable=FALSE,message=conditionMessage(e)); NULL})
      ar_predictions[[id]] <- dat |> transmute(pathogen,age_group,week_date,segment=seg,
        observed_pct=100*proportion,model=label,rho=rho,
        fitted_pct=100*as.numeric(fitted(fit)),
        lower_pct=if(is.null(z)) NA_real_ else 100*plogis(as.numeric(z$fit)-1.96*as.numeric(z$se.fit)),
        upper_pct=if(is.null(z)) NA_real_ else 100*plogis(as.numeric(z$fit)+1.96*as.numeric(z$se.fit)))
    }
    age_models[[key]] <- fits
  }
  # Checkpoint the fit log after each pathogen.
  write_csv(bind_rows(log_env$rows),file.path(out,'19_FIT_LOG.csv'))
}

# 06. EXPORT CORRELATION DIAGNOSTICS --------------------------
ar_fit <- bind_rows(ar_rows); ar_residuals <- bind_rows(ar_acf)
ar_pred <- bind_rows(ar_predictions); rho_summary <- bind_rows(rho_rows)
# Scores are descriptive: no comparison of different residual types as
# though they were the same, no automatic inference approval.
acf_summary <- ar_residuals |> group_by(pathogen,age_group,model,rho,residual_type) |>
  summarise(lag1=correlation[lag==1],valid_lags=sum(is.finite(correlation)),
            max_abs_lag_2_12=if(any(is.finite(correlation[lag>=2]))) max(abs(correlation[lag>=2]),na.rm=TRUE) else NA_real_,
            mean_abs_lag_1_12=if(any(is.finite(correlation))) mean(abs(correlation),na.rm=TRUE) else NA_real_,.groups='drop')
write_csv(rho_summary,file.path(out,'11_RHO_REFERENCE.csv'))
write_csv(ar_fit,file.path(out,'12_CORRELATION_MODEL_FIT.csv'))
write_csv(ar_residuals,file.path(out,'13_CORRELATION_RESIDUAL_ACF.csv'))
write_csv(acf_summary,file.path(out,'14_CORRELATION_DIAGNOSTIC_SUMMARY.csv'))
write_csv(bind_rows(ar_basis),file.path(out,'15_CORRELATION_BASIS_CHECKS.csv'))
write_csv(bind_rows(ar_cv),file.path(out,'16_CORRELATION_CONCURVITY.csv'))
write_csv(ar_pred,file.path(out,'17_CORRELATION_HISTORICAL_PREDICTIONS.csv'))
# Sensitivity of historical estimates to correlation specification.
ref_pred <- ar_pred |> filter(model=='BAM_independent') |>
  select(pathogen,age_group,week_date,independent_pct=fitted_pct)
curve_difference <- ar_pred |> filter(model!='BAM_independent') |>
  inner_join(ref_pred,by=c('pathogen','age_group','week_date')) |>
  group_by(pathogen,age_group,model,rho) |>
  summarise(matched_weeks=n(),mean_abs_difference_pp=mean(abs(fitted_pct-independent_pct)),
            max_abs_difference_pp=max(abs(fitted_pct-independent_pct)),.groups='drop')
write_csv(curve_difference,file.path(out,'18_CORRELATION_CURVE_SENSITIVITY.csv'))
fit_log <- bind_rows(log_env$rows)
# Explicit audit of the 36 pathogen-age series; absent fits are flagged.
series_audit <- expand.grid(pathogen=pathogens,age_group=c('All',ages),stringsAsFactors=FALSE) |>
  as_tibble() |> left_join(ar_fit |> group_by(pathogen,age_group) |>
    summarise(independent_ok=any(rho==0),ar_candidates=sum(rho!=0),
              reference_ar_ok=any(model=='BAM_AR_reference'),.groups='drop'),
    by=c('pathogen','age_group')) |>
  mutate(independent_ok=coalesce(independent_ok,FALSE),
         ar_candidates=coalesce(ar_candidates,0L),reference_ar_ok=coalesce(reference_ar_ok,FALSE))
write_csv(series_audit,file.path(out,'22_SERIES_AUDIT.csv'))
write_csv(fit_log,file.path(out,'19_FIT_LOG.csv'))
# Save reference and candidate fits for follow-up. No previous RDS overwritten.
saveRDS(age_models,'models/NVSN_GAM_REFINEMENT_06A.rds')
writeLines(capture.output(sessionInfo()),file.path(out,'20_SESSION_INFO.txt'))

# 07. FIGURES ------------------------------------------------
plot_theme <- theme_bw(base_size=13)+theme(panel.grid=element_blank(),
  plot.title=element_text(face='bold'),legend.position='bottom')
mean_curves <- bind_rows(full_predictions) |> inner_join(selection |> select(pathogen,chosen=model),by='pathogen') |>
  filter(model==chosen | model=='A12')
observed_curves <- mean_curves |> filter(model=='A12')
p1 <- ggplot(mean_curves,aes(week_date,fitted_pct,colour=model,
      group=interaction(model,segment)))+
  geom_line(data=observed_curves,aes(y=observed_pct,group=segment),colour='grey70',linewidth=0.35)+
  geom_line(linewidth=0.65)+facet_wrap(~pathogen,ncol=3)+
  labs(title='Reference and selected mean structures',x='Week ending',y='Expected positivity (%)',
       caption='Grey = observations. Historical fits; selection uses 2024-2025 development blocks.')+plot_theme
ggsave(file.path(out,'06A_01_MEAN_STRUCTURE_COMPARISON.png'),p1,width=15,height=10,dpi=300)
p2 <- ggplot(cv_scores,aes(model,rmse_pp,fill=model))+geom_col(na.rm=TRUE)+facet_wrap(~pathogen,ncol=3,scales='free_y')+
  guides(fill='none')+labs(title='Blocked development error',x='Candidate',y='RMSE (percentage points)',
  caption='13-week assessment blocks; not final forecast validation.')+plot_theme
ggsave(file.path(out,'06A_02_BLOCKED_DEVELOPMENT.png'),p2,width=15,height=10,dpi=300)
ref_acf <- ar_residuals |> filter(age_group=='All',model %in% c('BAM_independent','BAM_AR_reference'))
p3 <- ggplot(ref_acf,aes(lag,correlation,colour=interaction(model,residual_type),group=interaction(model,residual_type)))+
  geom_hline(yintercept=0,colour='grey60')+geom_line()+geom_point(size=1.1)+facet_wrap(~pathogen,ncol=3)+
  coord_cartesian(ylim=c(-1,1))+labs(title='Reference correlation diagnostics',x='Calendar lag (weeks)',y='Residual correlation',colour=NULL,
  caption='Pearson and standardized working residuals are different diagnostics.')+plot_theme
ggsave(file.path(out,'06A_03_OVERALL_RESIDUAL_ACF.png'),p3,width=15,height=10,dpi=300)
ref_curves <- ar_pred |> filter(age_group=='All',model %in% c('BAM_independent','BAM_AR_reference'))
p4 <- ggplot(ref_curves,aes(week_date,fitted_pct,colour=model,group=interaction(model,segment)))+
  geom_line(linewidth=0.65)+facet_wrap(~pathogen,ncol=3)+labs(title='Correlation sensitivity of historical fitted positivity',
  x='Week ending',y='Expected positivity (%)',colour=NULL)+plot_theme
ggsave(file.path(out,'06A_04_CORRELATION_SENSITIVITY.png'),p4,width=15,height=10,dpi=300)
# Age-specific reference fits only; if reference rho=0, retain independent.
age_ref <- ar_pred |> filter(age_group!='All') |> group_by(pathogen,age_group) |>
  filter(if(any(model=='BAM_AR_reference')) model=='BAM_AR_reference' else model=='BAM_independent') |> ungroup()
# Explicitly distinguish fallback in data table: no hidden substitution.
write_csv(age_ref |> distinct(pathogen,age_group,model,rho),file.path(out,'21_AGE_PLOT_MODEL_LABELS.csv'))
p5 <- ggplot(age_ref,aes(week_date,fitted_pct,colour=age_group,group=interaction(age_group,segment)))+
  geom_line(linewidth=0.65)+facet_wrap(~pathogen,ncol=3)+
  scale_colour_manual(values=c('0-11 months'='#D55E00','12-59 months'='#009E73','5-17 years'='#0072B2'))+
  labs(title='Separate broad-age historical fits',x='Week ending',y='Expected positivity (%)',colour='Age group',
  caption='Reference AR fit when available; otherwise independent (see model labels CSV). No formal age contrasts.')+plot_theme
ggsave(file.path(out,'06A_05_AGE_REFERENCE_TRENDS.png'),p5,width=15,height=10,dpi=300)

# 08. REVIEW -------------------------------------------------
print(selection |> select(pathogen,model,rmse_pp,best_rmse),n=Inf)
print(series_audit,n=Inf)
print(fit_log |> count(stage,usable),n=Inf)
print(fit_log |> filter(!usable | message!=''),n=Inf,width=Inf)
print(acf_summary |> filter(age_group=='All',model %in% c('BAM_independent','BAM_AR_reference')),n=Inf,width=Inf)
cat('\n06A complete. Review output/gam_refinement before Script 07.\n')
# STOP: do not report formal p-values or claim valid confidence intervals.
# Final correlation choice and dependence-aware inference require review.
#================
#.  checks

# 1. Provisional model selection
print(selection, n = Inf, width = Inf)

# 2. Model execution summary
fit_log |>
  count(stage, usable) |>
  print(n = Inf)

# 3. Errors and warnings
fit_log |>
  filter(!usable | message != "") |>
  print(n = Inf, width = Inf)

# 4. Coverage of all 36 time series
print(series_audit, n = Inf)

# 5. Overall residual autocorrelation
acf_summary |>
  filter(
    age_group == "All",
    model %in% c(
      "BAM_independent",
      "BAM_AR_reference"
    )
  ) |>
  print(n = Inf, width = Inf)




