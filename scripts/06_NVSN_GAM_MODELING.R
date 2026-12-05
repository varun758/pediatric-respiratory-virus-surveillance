# ============================================================
# 06_NVSN_GAM_MODELING.R | Version 2.1 | All nine NVSN pathogens
# Run from repository root after Scripts 01–05. No raw changes.
# Exploratory fractional-response GAMs, not patient-level models.
# One simple pathogen loop keeps identical methods reproducible.
# install.packages(c('dplyr','readr','ggplot2','mgcv'))
# ============================================================
library(dplyr)
library(readr)
library(ggplot2)
library(mgcv)

set.seed(2026)
dir.create('output/tables', recursive=TRUE, showWarnings=FALSE)
dir.create('output/figures', recursive=TRUE, showWarnings=FALSE)
dir.create('output/qc', recursive=TRUE, showWarnings=FALSE)
dir.create('models', showWarnings=FALSE)

# 01. INPUT AND VALIDATION ------------------------------------
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
historical <- read_csv(input, show_col_types=FALSE)
qc <- read_csv('output/qc/18_QC_DIAGNOSTICS.csv', show_col_types=FALSE)
stopifnot(nrow(qc)==12, all(qc$count==0))
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
ages <- c('0-11 months','12-59 months','5-17 years')
stopifnot(setequal(unique(historical$pathogen),pathogens),
          !anyNA(historical$small_denominator),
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
         eligible=!is.na(proportion) & !small_denominator) |>
  arrange(pathogen,age_group,week_date)
stopifnot(!anyNA(grid$week_date), all(grid$time==floor(grid$time)),
          all(as.POSIXlt(grid$week_date)$wday==6))
model_qc <- grid |> group_by(pathogen,age_group) |>
  summarise(rows=n(),eligible=sum(eligible),missing=sum(is.na(proportion)),
            flagged=sum(small_denominator),.groups='drop')
print(model_qc,n=Inf)
write_csv(model_qc,'output/qc/26_GAM_INPUT_QC.csv')
write_csv(tibble(input=input,md5=unname(tools::md5sum(input))), 'output/qc/27_GAM_INPUT_FINGERPRINT.csv')
if(nrow(historical)!=47025 || sum(grid$eligible)!=16395) {
  warning('Snapshot differs from expected December 1 counts; verify before interpreting.')
}

# 02. SMALL REUSABLE HELPERS ----------------------------------
# Helpers avoid duplicating identical model/diagnostic code 9 times.
# A failed model is recorded; it is never silently replaced.
fit_log <- new.env(parent=emptyenv())
fit_log$entries <- list()
fit_model <- function(formula, dat, pathogen, label, ar=FALSE, rho=0) {
  notes <- character()
  result <- tryCatch(withCallingHandlers({
    if(ar) {
      # Validate the segment flags before passing them to BAM.
      # Explicit extraction avoids tibble's missing-column fallback.
      stopifnot('ar_start' %in% names(dat), 'time' %in% names(dat),
                nrow(dat)>1L, !anyNA(dat$time), all(diff(dat$time)>0),
                is.finite(rho), abs(rho)<1)
      ar_flags <- dat[['ar_start']]
      stopifnot(is.logical(ar_flags), length(ar_flags)==nrow(dat),
                !anyNA(ar_flags),
                identical(unname(ar_flags), c(TRUE, diff(dat$time)!=1)))
      # BAM builds a model frame in the formula environment. Passing
      # dat$ar_start as an unevaluated expression can find a stale global
      # dat or fail to find dat at all. Supply evaluated arguments instead.
      # The quoted call contains the actual logical vector, not a reference
      # to a local or global object. Applies to both rho=0 and AR(1).
      bam_fit <- do.call(mgcv::bam, list(
        formula=formula, data=as.data.frame(dat),
        family=quasibinomial(), method='fREML', discrete=TRUE,
        rho=rho, AR.start=ar_flags, knots=list(phase=c(0,1))))
      stopifnot(length(fitted(bam_fit))==nrow(dat))
      # If mgcv retains the model-frame AR.start field, verify it too.
      if (!is.null(bam_fit$model) && '(AR.start)' %in% names(bam_fit$model)) {
        stopifnot(identical(as.logical(bam_fit$model[['(AR.start)']]),
                            unname(ar_flags)))
      }
      bam_fit
    } else {
      gam(formula, data=dat, family=quasibinomial(), method='REML',
          knots=list(phase=c(0,1)))
    }
  }, warning=function(w) {
    notes <<- c(notes,conditionMessage(w)); invokeRestart('muffleWarning')
  }), error=function(e) {notes <<- c(notes,conditionMessage(e)); NULL})
  fit_log$entries[[length(fit_log$entries)+1L]] <- tibble(
    pathogen=pathogen, model=label, fitted=!is.null(result),
    converged=if(is.null(result)) FALSE else isTRUE(result$converged),
    message=paste(unique(notes),collapse=' | '))
  result
}

# Exact calendar lag: do not treat weeks separated by gaps as adjacent.
# Return NA when there are too few pairs or a constant series.
lag_cor <- function(r, time, lag=1L) {
  previous <- r[match(time-lag,time)]
  ok <- is.finite(r) & is.finite(previous)
  if(sum(ok)<3 || sd(r[ok])==0 || sd(previous[ok])==0) return(NA_real_)
  cor(r[ok],previous[ok])
}

# Prediction for historical expected positivity (not future intervals).
predict_curve <- function(fit, dat, label) {
  if(is.null(fit)) return(tibble())
  pred <- predict(fit,newdata=dat,type='link',se.fit=TRUE,unconditional=FALSE)
  dat |> mutate(model=label, fitted_pct=100*plogis(as.numeric(pred$fit)),
                lower_pct=100*plogis(as.numeric(pred$fit)-1.96*as.numeric(pred$se.fit)),
                upper_pct=100*plogis(as.numeric(pred$fit)+1.96*as.numeric(pred$se.fit)))
}

# 03. MODEL FORMULAS (equal observation weights) ---------------
f0 <- proportion ~ 1
f1 <- proportion ~ s(time,k=12)
f2 <- proportion ~ s(phase,bs='cc',k=12)
f3 <- proportion ~ s(time,k=12)+s(phase,bs='cc',k=12)
f4 <- proportion ~ age_group+s(time,by=age_group,k=12)
f5 <- proportion ~ age_group+s(time,by=age_group,k=12)+s(phase,by=age_group,bs='cc',k=12)

# 04. OUTPUT LISTS --------------------------------------------
all_models <- list(); fit_rows <- list(); smooth_rows <- list()
coef_rows <- list(); basis_rows <- list(); concurvity_rows <- list()
acf_rows <- list(); predicted_rows <- list(); phase_rows <- list()
trend_rows <- list(); age_rows <- list(); sensitivity_rows <- list(); rho_rows <- list()

# 05. FIT ALL NINE PATHOGENS -----------------------------------
for (p in pathogens) {
  cat('\nModeling:',p,'\n')
  overall <- grid |> filter(pathogen==p,age_group=='All',eligible) |> arrange(time)
  broad <- grid |> filter(pathogen==p,age_group %in% ages,eligible) |>
    mutate(age_group=factor(age_group,levels=ages)) |> arrange(age_group,time)
  overall_sens <- grid |> filter(pathogen==p,age_group=='All',!is.na(proportion)) |> arrange(time)
  broad_sens <- grid |> filter(pathogen==p,age_group %in% ages,!is.na(proportion)) |>
    mutate(age_group=factor(age_group,levels=ages)) |> arrange(age_group,time)
  stopifnot(nrow(overall)>50,all(table(broad$age_group)>50))
  overall$ar_start <- c(TRUE,diff(overall$time)!=1)
  stopifnot(is.logical(overall$ar_start), !anyNA(overall$ar_start),
            length(overall$ar_start)==nrow(overall), overall$ar_start[1])
  
  # Overall models and separate broad-age models (no overlapping All).
  m0 <- fit_model(f0,overall,p,'M0')
  m1 <- fit_model(f1,overall,p,'M1')
  m2 <- fit_model(f2,overall,p,'M2')
  m3 <- fit_model(f3,overall,p,'M3')
  m4 <- fit_model(f4,broad,p,'M4')
  m5 <- fit_model(f5,broad,p,'M5')
  
  # Matched BAM comparison. rho estimated from consecutive-week Pearson residuals.
  # For non-Gaussian BAM this is a working-residual approximation, not exact GLS.
  m6_ind <- fit_model(f3,overall,p,'M6_independent',ar=TRUE,rho=0)
  rho_raw <- if(is.null(m6_ind) || !isTRUE(m6_ind$converged)) NA_real_ else lag_cor(residuals(m6_ind,type='pearson'),overall$time)
  rho <- if(is.finite(rho_raw)) max(-0.95,min(0.95,rho_raw)) else NA_real_
  m6 <- if(is.finite(rho)) fit_model(f3,overall,p,'M6_AR1',ar=TRUE,rho=rho) else NULL
  if(!is.finite(rho)) fit_log$entries[[length(fit_log$entries)+1L]] <- tibble(
    pathogen=p,model='M6_AR1',fitted=FALSE,converged=FALSE,message='rho not estimable')
  rho_rows[[p]] <- tibble(pathogen=p,rho_raw=rho_raw,rho_used=rho,
                          segments=sum(overall$ar_start),
                          eligible_weeks=nrow(overall),
                          calendar_gaps=sum(diff(overall$time)!=1),
                          independent_fitted=!is.null(m6_ind),
                          ar1_fitted=!is.null(m6))
  m7 <- fit_model(f3,overall_sens,p,'M7')
  m7_age <- fit_model(f5,broad_sens,p,'M7_age')
  
  models <- list(M0=m0,M1=m1,M2=m2,M3=m3,M4=m4,M5=m5,
                 M6_independent=m6_ind,M6_AR1=m6,M7=m7,M7_age=m7_age)
  all_models[[p]] <- models
  # One flat diagnostic loop; every model gets the same summary.
  for(label in names(models)) {
    fit <- models[[label]]
    if(is.null(fit)) next
    dat <- if(label %in% c('M4','M5')) broad else if(label=='M7') overall_sens else if(label=='M7_age') broad_sens else overall
    sm <- summary(fit)
    err <- 100*(dat$proportion-as.numeric(fitted(fit)))
    key <- paste(p,label,sep='|')
    fit_rows[[key]] <- tibble(pathogen=p,model=label,n=nrow(dat),
                              edf=sum(fit$edf),deviance_explained=sm$dev.expl,
                              mae_pp=mean(abs(err)),rmse_pp=sqrt(mean(err^2)),
                              converged=isTRUE(fit$converged),
                              rho=if(label=='M6_AR1') rho else 0)
    st <- sm$s.table
    if(!is.null(st) && nrow(st)>0) smooth_rows[[key]] <- tibble(
      pathogen=p,model=label,term=rownames(st),edf=st[,1],ref_df=st[,2],
      statistic=st[,3],p_value=st[,ncol(st)])
    pt <- sm$p.table
    if(!is.null(pt)) coef_rows[[key]] <- tibble(pathogen=p,model=label,
                                                term=rownames(pt),estimate=pt[,1],std_error=pt[,2],statistic=pt[,3],p_value=pt[,ncol(pt)])
    if(label %in% c('M3','M5','M6_AR1')) {
      kc <- tryCatch(k.check(fit),error=function(e) NULL)
      if(!is.null(kc)) basis_rows[[key]] <- tibble(pathogen=p,model=label,
                                                   term=rownames(kc),k_prime=kc[,1],edf=kc[,2],k_index=kc[,3],p_value=kc[,4])
      cv <- tryCatch(concurvity(fit,full=TRUE),error=function(e) NULL)
      if(!is.null(cv)) concurvity_rows[[key]] <- tibble(pathogen=p,model=label,
                                                        term=colnames(cv),worst=cv['worst',],observed=cv['observed',],estimate=cv['estimate',])
    }
    # Exact-lag residual diagnostics separately by age, including AR working residuals.
    res <- as.numeric(residuals(fit,type='pearson'))
    tmp <- dat |> mutate(residual=res)
    if(label %in% c('M3','M5','M6_independent','M6_AR1')) {
      acf_rows[[key]] <- tmp |> group_by(age_group) |>
        reframe(lag=1:12, correlation=vapply(1:12, function(j) lag_cor(residual,time,j),numeric(1))) |>
        mutate(pathogen=p,model=label,residual_type='Pearson')
      if(label=='M6_AR1' && length(fit$std.rsd)==nrow(dat)) {
        acf_rows[[paste0(key,'|working')]] <- tibble(pathogen=p,model=label,age_group='All',lag=1:12,
                                                     correlation=vapply(1:12,function(j) lag_cor(fit$std.rsd,dat$time,j),numeric(1)),residual_type='Standardized working')
      }
    }
  }
  
  # 06. PREDICTION OUTPUTS FOR THIS PATHOGEN ------------------
  # Historical points restricted to eligible observations; segment IDs prevent lines bridging gaps.
  overall <- overall |> mutate(segment=cumsum(c(TRUE,diff(time)!=1)))
  broad <- broad |> group_by(age_group) |> mutate(segment=cumsum(c(TRUE,diff(time)!=1))) |> ungroup()
  pred <- predict_curve(m3,overall,'M3')
  predicted_rows[[p]] <- pred
  age_rows[[p]] <- predict_curve(m5,broad,'M5')
  phase_grid <- tibble(pathogen=p,time=median(overall$time),phase=seq(0,1,length.out=200))
  phase_rows[[p]] <- predict_curve(m3,phase_grid,'M3')
  # Conditional time effect at midyear, not the actual weekly fitted series.
  trend_grid <- overall |> mutate(phase=0.5)
  trend_rows[[p]] <- predict_curve(m3,trend_grid,'M3')
  sensitivity_rows[[p]] <- bind_rows(predict_curve(m3,overall,'Primary'),
                                     predict_curve(m7,overall,'Include flags'),
                                     predict_curve(m5,broad,'Primary'),
                                     predict_curve(m7_age,broad,'Include flags'))
}

# 07. EXPORT MODEL OBJECTS, TABLES AND LOGS ---------------------
model_fit <- bind_rows(fit_rows)
smooth_effects <- bind_rows(smooth_rows)
model_coefficients <- bind_rows(coef_rows)
basis_checks <- bind_rows(basis_rows)
concurvity_checks <- bind_rows(concurvity_rows)
residual_acf <- bind_rows(acf_rows)
model_log <- bind_rows(fit_log$entries)
rho_summary <- bind_rows(rho_rows)
predictions <- bind_rows(predicted_rows)
seasonal_profiles <- bind_rows(phase_rows)
trend_profiles <- bind_rows(trend_rows)
age_predictions <- bind_rows(age_rows)
sensitivity_predictions <- bind_rows(sensitivity_rows)
# BH within each overall M3 smooth-term family across nine pathogens.
# These are exploratory p-values; serial dependence may invalidate them.
if(nrow(smooth_effects)>0) {
  smooth_effects <- smooth_effects |> group_by(model,term) |>
    mutate(p_bh_exploratory=if_else(model=='M3',p.adjust(p_value,method='BH',n=length(pathogens)),NA_real_)) |> ungroup()
}
write_csv(model_fit,'output/tables/10_GAM_MODEL_FIT.csv')
write_csv(smooth_effects,'output/tables/11_GAM_SMOOTH_EFFECTS.csv')
write_csv(model_coefficients,'output/tables/12_GAM_COEFFICIENTS.csv')
write_csv(basis_checks,'output/tables/13_GAM_BASIS_CHECKS.csv')
write_csv(concurvity_checks,'output/tables/14_GAM_CONCURVITY.csv')
write_csv(residual_acf,'output/tables/15_GAM_RESIDUAL_ACF.csv')
write_csv(rho_summary,'output/tables/16_GAM_AR1_RHO.csv')
write_csv(predictions,'output/tables/17_GAM_OVERALL_PREDICTIONS.csv')
write_csv(age_predictions,'output/tables/18_GAM_AGE_PREDICTIONS.csv')
write_csv(seasonal_profiles,'output/tables/19_GAM_SEASONAL_PROFILES.csv')
write_csv(trend_profiles,'output/tables/20_GAM_TREND_PROFILES.csv')
write_csv(sensitivity_predictions,'output/tables/21_GAM_SENSITIVITY_PREDICTIONS.csv')
write_csv(model_log,'output/qc/28_GAM_MODEL_LOG.csv')
saveRDS(all_models,'models/06_NVSN_MULTIPATHOGEN_GAM.rds')
writeLines(capture.output(sessionInfo()),'output/qc/29_GAM_SESSION_INFO.txt')
print(model_log,n=Inf)
# Stop before plots if a required primary model failed or did not converge.
if(any(!model_log$fitted[model_log$model %in% c('M3','M5')] |
       !model_log$converged[model_log$model %in% c('M3','M5')])) {
  stop('Primary model failure/nonconvergence. Review 28_GAM_MODEL_LOG.csv.')
}

# 08. FIGURES -------------------------------------------------
plot_theme <- theme_bw(base_size=13)+theme(panel.grid=element_blank(),legend.position='bottom',plot.title=element_text(face='bold'))
age_colors <- c('0-11 months'='#D55E00','12-59 months'='#009E73','5-17 years'='#0072B2')
p13 <- ggplot(trend_profiles,aes(week_date,fitted_pct,group=segment))+
  geom_line(color='#0072B2')+facet_wrap(~pathogen,ncol=3)+
  labs(title='Conditional long-term positivity trends',x='Week ending',y='Expected positivity (%)',caption='M3; annual phase fixed at 0.5. Descriptive model estimates.')+plot_theme
ggsave('output/figures/13_GAM_LONG_TERM_TRENDS.png',p13,width=15,height=10,dpi=300)
p14 <- ggplot(seasonal_profiles,aes(phase,fitted_pct))+geom_line(color='#0072B2')+
  facet_wrap(~pathogen,ncol=3)+scale_x_continuous(breaks=c(0,.25,.5,.75,1),labels=c('Jan','Apr','Jul','Oct','Jan'))+
  labs(title='Estimated recurring annual patterns',x='Annual phase',y='Expected positivity (%)',caption='M3; time fixed at each pathogen median eligible week.')+plot_theme
ggsave('output/figures/14_GAM_SEASONAL_PATTERNS.png',p14,width=15,height=10,dpi=300)
p15 <- ggplot(age_predictions,aes(week_date,fitted_pct,color=age_group,group=interaction(age_group,segment)))+
  geom_line()+facet_wrap(~pathogen,ncol=3)+scale_color_manual(values=age_colors)+
  labs(title='Age-specific modeled positivity',x='Week ending',y='Expected positivity (%)',color='Age group')+plot_theme
ggsave('output/figures/15_GAM_AGE_TRENDS.png',p15,width=15,height=10,dpi=300)
p16 <- ggplot(predictions,aes(week_date,group=segment))+
  geom_line(aes(y=positivity,color='Observed'),linewidth=.35)+geom_line(aes(y=fitted_pct,color='Fitted'),linewidth=.7)+
  scale_color_manual(values=c(Observed='grey55',Fitted='#0072B2'))+facet_wrap(~pathogen,ncol=3)+
  labs(title='Observed versus fitted weekly positivity',x='Week ending',y='Positivity (%)',color=NULL,caption='In-sample fit, not forecast validation.')+plot_theme
ggsave('output/figures/16_GAM_OBSERVED_FITTED.png',p16,width=15,height=10,dpi=300)
p17 <- residual_acf |> filter(age_group=='All',model %in% c('M3','M6_independent','M6_AR1')) |>
  ggplot(aes(lag,correlation,color=interaction(model,residual_type,sep=' / ')))+
  geom_hline(yintercept=0,color='grey60')+geom_line()+geom_point(size=1)+facet_wrap(~pathogen,ncol=3)+
  labs(title='Calendar-aligned residual autocorrelation',x='Lag (weeks)',y='Residual correlation',color=NULL)+plot_theme
ggsave('output/figures/17_GAM_RESIDUAL_ACF.png',p17,width=15,height=10,dpi=300)
p18 <- sensitivity_predictions |> filter(age_group=='All') |>
  ggplot(aes(week_date,fitted_pct,color=model,group=interaction(model,segment)))+
  geom_line()+facet_wrap(~pathogen,ncol=3)+
  labs(title='Sensitivity to small-denominator exclusions',x='Week ending',y='Expected positivity (%)',color=NULL,caption='Both models evaluated on the same primary eligible weeks.')+plot_theme
ggsave('output/figures/18_GAM_SENSITIVITY.png',p18,width=15,height=10,dpi=300)
p19 <- ggplot(predictions,aes(week_date,fitted_pct,group=segment))+
  geom_ribbon(aes(ymin=lower_pct,ymax=upper_pct),fill='#0072B2',alpha=.18)+geom_line(color='#0072B2')+
  facet_wrap(~pathogen,ncol=3)+labs(title='Historical expected positivity with conditional intervals',x='Week ending',y='Expected positivity (%)',caption='M3 pointwise 95% model-based intervals; temporal dependence may invalidate coverage. Not forecast intervals.')+plot_theme
ggsave('output/figures/19_GAM_MODEL_INTERVALS.png',p19,width=15,height=10,dpi=300)

# 09. REVIEW BEFORE INFERENCE ---------------------------------
print(model_qc,n=Inf)
print(model_fit |> filter(model %in% c('M3','M5','M6_AR1')),n=Inf)
print(rho_summary,n=Inf)
print(basis_checks |> filter(model=='M3'),n=Inf)
print(residual_acf |> filter(age_group=='All',lag==1),n=Inf)
print(model_log |> filter(!fitted | !converged | message!=''),n=Inf)
# Explicit audit of all planned fits; warnings remain visible in the log.
stopifnot(nrow(model_log)==length(pathogens)*10L,
          anyDuplicated(model_log[c('pathogen','model')])==0)
print(model_log |> count(model,fitted,converged),n=Inf)
if(any(!model_log$fitted | !model_log$converged)) {
  warning('Some planned models failed or did not converge. Review 28_GAM_MODEL_LOG.csv.')
}
cat('\nScript 06 v2.1 complete. Review warnings, basis checks and residual dependence before inference.\n')

#============

model_log |>
  count(fitted, converged) |>
  print(n = Inf)
model_log |>
  filter(!fitted | !converged | message != "") |>
  print(n = Inf, width = Inf)
print(rho_summary, n = Inf, width = Inf)




