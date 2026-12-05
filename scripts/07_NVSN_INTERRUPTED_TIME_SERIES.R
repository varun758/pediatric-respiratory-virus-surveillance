# ============================================================
# 07_NVSN_INTERRUPTED_TIME_SERIES.R | Version 1.0
# NVSN ARI: segmented fractional-logit regression
# Run from repository root after Scripts 01-06A.
# Exploratory ecological associations, NOT intervention effects.
# No raw/processed files or earlier analytical outputs are changed.
# ============================================================
library(dplyr)
library(readr)
library(ggplot2)

# 01. INPUT AND RESEARCH SNAPSHOT --------------------------------
out <- 'output/interrupted_time_series'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create('models', showWarnings=FALSE)
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
historical <- read_csv(input, show_col_types=FALSE)
qc <- read_csv('output/qc/18_QC_DIAGNOSTICS.csv', show_col_types=FALSE)
fp <- read_csv('output/gam_refinement/00_INPUT_FINGERPRINT.csv', show_col_types=FALSE)
stopifnot(nrow(qc)==12L, all(qc$count==0), nrow(fp)==1L,
          identical(as.character(fp$md5),unname(tools::md5sum(input))),
          nrow(historical)==47025L, !anyNA(historical$small_denominator),
          anyDuplicated(historical[c('week_date','pathogen','age_group')])==0,
          all(is.na(historical$positivity) | between(historical$positivity,0,100)))
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
ages <- c('All','0-11 months','12-59 months','5-17 years')
origin <- min(as.Date(historical$week_date))
grid <- historical |>
  filter(age_group %in% ages) |>
  mutate(week_date=as.Date(week_date),
         time=as.numeric(week_date-origin)/7,
         yr=as.integer(format(week_date,'%Y')),
         phase=as.numeric(week_date-as.Date(paste0(yr,'-01-01')))/
           as.numeric(as.Date(paste0(yr+1L,'-01-01'))-as.Date(paste0(yr,'-01-01'))),
         proportion=positivity/100,
         eligible=!is.na(proportion) & !small_denominator) |>
  arrange(pathogen,age_group,week_date)
stopifnot(sum(grid$eligible)==16395L, setequal(unique(grid$pathogen),pathogens),
          all(grid$time==floor(grid$time)),all(as.POSIXlt(grid$week_date)$wday==6L))
write_csv(tibble(input=input,md5=unname(tools::md5sum(input)),origin=origin),file.path(out,'00_INPUT_FINGERPRINT.csv'))

# 02. ANALYTICAL SPECIFICATIONS ----------------------------------
# Use first Saturday on/after provisional calendar boundaries.
# SARS-CoV-2 has no pre-pandemic baseline: omit first interruption.
# July 2023 is a descriptive recent-era boundary, NOT exact rollout.
# RSV-specific later boundary (Oct 2023) is a sensitivity choice only.
base_dates <- as.Date(c('2020-03-07','2021-07-03','2023-07-01'))
break_names <- c('Disruption','Resurgence','Recent')
# Equal weekly weights: testing denominators are unavailable.
# Fixed two annual harmonics primary; alternative shape and timing checks.
# HAC covariance: Bartlett kernel, actual calendar lags, bandwidth 8 weeks.
# It is asymptotic, conditional on mean specification; not causal inference.
specs <- tibble(spec=c('Primary','HAC4','HAC12','Harmonic3','EraSeason',
                       'Earlier4wk','Later4wk','IncludeFlags','RSV_Oct2023'),
                harmonics=c(2L,2L,2L,3L,2L,2L,2L,2L,2L),
                bandwidth=c(8L,4L,12L,8L,8L,8L,8L,8L,8L),
                shift=c(0L,0L,0L,0L,0L,-4L,4L,0L,0L),
                era_season=c(FALSE,FALSE,FALSE,FALSE,TRUE,FALSE,FALSE,FALSE,FALSE),
                include_flags=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,TRUE,FALSE))
write_csv(specs,file.path(out,'01_SPECIFICATIONS.csv'))

# 03. SMALL REUSABLE HELPERS ------------------------------------
# Numeric columns keep counterfactual construction explicit and auditable.
make_design <- function(d, breaks, harmonics, era_season) {
  d$t_year <- d$time/52
  for(j in seq_along(breaks)) {
    b <- as.numeric(breaks[j]-origin)/7
    d[[paste0('level',j)]] <- as.numeric(d$time>=b)
    d[[paste0('slope',j)]] <- pmax(d$time-b,0)/52
  }
  for(h in seq_len(harmonics)) {
    d[[paste0('sin',h)]] <- sin(2*pi*h*d$phase)
    d[[paste0('cos',h)]] <- cos(2*pi*h*d$phase)
  }
  if(era_season) {
    for(j in seq_along(breaks)) for(h in seq_len(harmonics)) {
      d[[paste0('ls',j,'_',h)]] <- d[[paste0('level',j)]]*d[[paste0('sin',h)]]
      d[[paste0('lc',j,'_',h)]] <- d[[paste0('level',j)]]*d[[paste0('cos',h)]]
    }
  }
  d
}

# HAC sandwich for equal-weight fractional logit score X*(y-mu).
# Exact week matching means gaps never become adjacent observations.
# Quasibinomial dispersion is NOT applied again to the robust sandwich.
hac_cov <- function(fit, time, bandwidth) {
  X <- model.matrix(fit); mu <- fitted(fit); y <- fit$y
  stopifnot(nrow(X)==length(time), !anyDuplicated(time), all(diff(time)>0))
  W <- mu*(1-mu)
  bread <- solve(crossprod(X,X*W))
  score <- X*as.numeric(y-mu)
  meat <- crossprod(score)
  for(lag in seq_len(bandwidth)) {
    ix <- which(!is.na(match(time-lag,time)))
    jx <- match(time[ix]-lag,time)
    if(length(ix)>0L) {
      g <- crossprod(score[ix,,drop=FALSE],score[jx,,drop=FALSE])
      meat <- meat+(1-lag/(bandwidth+1))*(g+t(g))
    }
  }
  V <- bread %*% meat %*% bread * nrow(X)/(nrow(X)-ncol(X))
  (V+t(V))/2
}

calendar_acf <- function(resid,time,max_lag=12L) {
  bind_rows(lapply(seq_len(max_lag),function(lag) {
    ix <- which(!is.na(match(time-lag,time))); jx <- match(time[ix]-lag,time)
    r <- if(length(ix)>2L && sd(resid[ix])>0 && sd(resid[jx])>0) cor(resid[ix],resid[jx]) else NA_real_
    tibble(lag=lag,pairs=length(ix),correlation=r)
  }))
}

# Predict on the link scale; delta-method robust intervals for differences.
# For a boundary contrast, remove ONLY that boundary's terms, keeping prior
# changes intact. Evaluate before any subsequent boundary. This is a
# continuation of the fitted previous segment, not a causal counterfactual.
contrast_at <- function(fit,V,row,j,era_season) {
  a <- model.matrix(delete.response(terms(fit)),row)
  cf <- row
  cf[[paste0('level',j)]] <- 0
  cf[[paste0('slope',j)]] <- 0
  if(era_season) {
    nm <- grep(paste0('^l[sc]',j,'_'),names(cf),value=TRUE)
    cf[nm] <- 0
  }
  b <- model.matrix(delete.response(terms(fit)),cf)
  p1 <- as.numeric(plogis(a %*% coef(fit)))
  p0 <- as.numeric(plogis(b %*% coef(fit)))
  grad <- as.numeric(100*(p1*(1-p1)*a-p0*(1-p0)*b))
  se <- sqrt(max(0,as.numeric(t(grad)%*%V%*%grad)))
  diff <- 100*(p1-p0)
  tibble(expected_pct=100*p1,continuation_pct=100*p0,
         difference_pp=diff,se_pp=se,lower_pp=max(-100,diff-1.96*se),
         upper_pp=min(100,diff+1.96*se),
         relative_change_pct=if(p0>=0.01) 100*(p1/p0-1) else NA_real_,
         p_value=if(se>0) 2*pnorm(-abs(diff/se)) else NA_real_)
}

# 04. FIT ONE PATHOGEN-AGE-SPECIFICATION ------------------------
# Primary: all ages and three broad age groups separately.
# Age-specific outputs are exploratory; no direct cross-age tests here.
# Sensitivities: all ages for every pathogen, and RSV broad age groups.
# Minimum 26 eligible weeks per segment; no imputation.
fit_series <- function(p,a,sp) {
  breaks <- base_dates+7L*sp$shift
  if(sp$spec=='RSV_Oct2023') breaks[3] <- as.Date('2023-10-07')
  labels <- break_names
  if(p=='SARS-CoV-2') {breaks <- breaks[-1]; labels <- labels[-1]}
  d <- grid |> filter(pathogen==p,age_group==a,!is.na(proportion),
                      sp$include_flags | !small_denominator)
  d <- make_design(d,breaks,sp$harmonics,sp$era_season)
  segment <- findInterval(as.numeric(d$week_date),as.numeric(breaks))+1L
  counts <- tabulate(segment,nbins=length(breaks)+1L)
  if(any(counts<26L)) stop('Fewer than 26 eligible weeks in a segment')
  cols <- c('t_year',grep('^(level|slope|sin|cos|ls[0-9]|lc[0-9])',names(d),value=TRUE))
  fit <- glm(reformulate(cols,response='proportion'),data=d,
             family=quasibinomial(link='logit'),control=glm.control(maxit=100))
  X <- model.matrix(fit)
  if(!fit$converged || fit$rank<ncol(X) || any(!is.finite(coef(fit)))) stop('Nonconvergence or rank deficiency')
  V <- hac_cov(fit,d$time,sp$bandwidth)
  if(any(!is.finite(V)) || any(diag(V)< -1e-10)) stop('Invalid robust covariance')
  se <- sqrt(pmax(diag(V),0)); beta <- coef(fit)
  co <- tibble(term=names(beta),estimate=unname(beta),robust_se=se,
               lower=beta-1.96*se,upper=beta+1.96*se,
               p_value=ifelse(se>0,2*pnorm(-abs(beta/se)),NA_real_))
  eta <- predict(fit,type='link'); link_se <- sqrt(pmax(rowSums((X%*%V)*X),0))
  predictions <- tibble(week_date=d$week_date,observed_pct=d$positivity,
                        fitted_pct=100*plogis(eta),lower_pct=100*plogis(eta-1.96*link_se),
                        upper_pct=100*plogis(eta+1.96*link_se),segment=segment)
  contrasts <- list()
  for(j in seq_along(breaks)) {
    for(h in c(0L,26L,52L)) {
      target <- breaks[j]+7L*h
      if(j<length(breaks) && target>=breaks[j+1L]) next
      if(target<min(d$week_date) || target>max(d$week_date)) next
      row <- d[d$week_date==target,,drop=FALSE]
      # Require actual eligible target week; do not silently extrapolate gaps.
      if(nrow(row)!=1L) next
      contrasts[[length(contrasts)+1L]] <- bind_cols(
        tibble(boundary=labels[j],boundary_date=breaks[j],horizon_weeks=h,target_date=target),
        contrast_at(fit,V,row,j,sp$era_season))
    }
  }
  acf <- calendar_acf(residuals(fit,type='pearson'),d$time)
  list(fit=fit,V=V,co=co,pred=predictions,contrasts=bind_rows(contrasts),acf=acf,
       diagnostics=tibble(n=nrow(d),min_segment_weeks=min(counts),rank=fit$rank,
         condition_number=kappa(X,exact=TRUE),dispersion=summary(fit)$dispersion,
         deviance_explained=1-fit$deviance/fit$null.deviance,
         mae_pp=mean(abs(d$positivity-100*fitted(fit))),
         rmse_pp=sqrt(mean((d$positivity-100*fitted(fit))^2))))
}

# 05. RUN MODELS AND CAPTURE WARNINGS ----------------------------
logs <- list(); coefficients <- list(); predictions <- list(); contrasts <- list()
acfs <- list(); diagnostics <- list(); models <- list()
for(p in pathogens) {
  for(a in ages) {
    for(i in seq_len(nrow(specs))) {
      sp <- specs[i,]
      if(a!='All' && p!='RSV' && sp$spec!='Primary') next
      if(sp$spec=='RSV_Oct2023' && p!='RSV') next
      key <- paste(p,a,sp$spec,sep=' | ')
      notes <- character()
      result <- tryCatch(withCallingHandlers(fit_series(p,a,sp),warning=function(w) {
        notes <<- c(notes,conditionMessage(w)); invokeRestart('muffleWarning')
      }),error=function(e) {notes <<- c(notes,conditionMessage(e)); NULL})
      id <- tibble(pathogen=p,age_group=a,spec=sp$spec)
      logs[[key]] <- bind_cols(id,tibble(usable=!is.null(result),message=paste(unique(notes),collapse=' | ')))
      if(is.null(result)) next
      coefficients[[key]] <- bind_cols(id[rep(1,nrow(result$co)),],result$co)
      predictions[[key]] <- bind_cols(id[rep(1,nrow(result$pred)),],result$pred)
      if(nrow(result$contrasts)>0) contrasts[[key]] <- bind_cols(id[rep(1,nrow(result$contrasts)),],result$contrasts)
      acfs[[key]] <- bind_cols(id[rep(1,nrow(result$acf)),],result$acf)
      diagnostics[[key]] <- bind_cols(id,result$diagnostics)
      if(sp$spec=='Primary') models[[key]] <- list(fit=result$fit,robust_vcov=result$V)
    }
  }
}
fit_log <- bind_rows(logs)
write_csv(fit_log,file.path(out,'02_FIT_LOG.csv'))
print(count(fit_log,spec,usable),n=Inf)
if(length(diagnostics)==0L) stop('No usable models; inspect 02_FIT_LOG.csv')
model_fit <- bind_rows(diagnostics)
coef_table <- bind_rows(coefficients)
its_predictions <- bind_rows(predictions)
its_contrasts <- bind_rows(contrasts)
residual_acf <- bind_rows(acfs)
# Primary exploratory multiplicity family: all-age, 26-week contrasts
# across pathogens and estimable boundaries. Other contrasts are descriptive.
its_contrasts$p_bh_primary <- NA_real_
idx <- which(its_contrasts$spec=='Primary' & its_contrasts$age_group=='All' & its_contrasts$horizon_weeks==26L)
its_contrasts$p_bh_primary[idx] <- p.adjust(its_contrasts$p_value[idx],method='BH')
write_csv(model_fit,file.path(out,'03_MODEL_FIT.csv'))
write_csv(coef_table,file.path(out,'04_COEFFICIENTS_HAC.csv'))
write_csv(its_predictions,file.path(out,'05_FITTED_POSITIVITY.csv'))
write_csv(its_contrasts,file.path(out,'06_BOUNDARY_CONTRASTS.csv'))
write_csv(residual_acf,file.path(out,'07_RESIDUAL_ACF.csv'))

# 06. SENSITIVITY COMPARISONS -----------------------------------
# Match horizon/boundary; alternate dates imply different target dates.
# Do not interpret these differences as pure covariance sensitivity.
primary <- its_contrasts |> filter(spec=='Primary') |>
  select(pathogen,age_group,boundary,horizon_weeks,primary_date=target_date,
         primary_difference_pp=difference_pp)
sensitivity <- its_contrasts |> filter(spec!='Primary') |>
  left_join(primary,by=c('pathogen','age_group','boundary','horizon_weeks')) |>
  mutate(change_from_primary_pp=difference_pp-primary_difference_pp)
write_csv(sensitivity,file.path(out,'08_SENSITIVITY_CONTRASTS.csv'))
coverage <- grid |> group_by(pathogen,age_group) |>
  summarise(rows=n(),eligible=sum(eligible),missing=sum(is.na(proportion)),
            flagged=sum(small_denominator),.groups='drop')
write_csv(coverage,file.path(out,'09_SERIES_COVERAGE.csv'))
saveRDS(models,'models/NVSN_ITS_07.rds')
writeLines(capture.output(sessionInfo()),file.path(out,'10_SESSION_INFO.txt'))

# 07. FIGURES --------------------------------------------------
plot_theme <- theme_bw(base_size=13)+theme(panel.grid=element_blank(),
  plot.title=element_text(face='bold'),legend.position='bottom')
# Show all observed eligible weeks; lines break at gaps.
pd <- its_predictions |> filter(spec=='Primary',age_group=='All') |>
  group_by(pathogen) |> arrange(week_date,.by_group=TRUE) |>
  mutate(run=cumsum(coalesce(as.numeric(week_date-lag(week_date))!=7,TRUE))) |> ungroup()
bd <- bind_rows(lapply(pathogens,function(p) tibble(pathogen=p,
  boundary_date=if(p=='SARS-CoV-2') base_dates[-1] else base_dates)))
p1 <- ggplot(pd,aes(week_date,group=interaction(pathogen,run)))+
  geom_ribbon(aes(ymin=lower_pct,ymax=upper_pct),fill='#0072B2',alpha=.13)+
  geom_line(aes(y=observed_pct),colour='grey55',linewidth=.35)+
  geom_line(aes(y=fitted_pct),colour='#0072B2',linewidth=.75)+
  geom_vline(data=bd,aes(xintercept=boundary_date),inherit.aes=FALSE,linetype=2,colour='#D55E00')+
  facet_wrap(~pathogen,ncol=3)+labs(title='Segmented seasonal regression: all ages',x='Week ending',y='Positivity (%)',
    caption='Shading: approximate pointwise 95% calendar-HAC intervals; exploratory era boundaries.')+plot_theme
p2 <- its_contrasts |> filter(spec=='Primary',age_group=='All',horizon_weeks==26L) |>
  ggplot(aes(difference_pp,pathogen,colour=boundary))+
  geom_vline(xintercept=0,colour='grey60')+geom_pointrange(aes(xmin=lower_pp,xmax=upper_pp),orientation='y')+
  facet_wrap(~boundary,ncol=3)+labs(title='Modeled differences 26 weeks after era boundaries',x='Difference from previous segment continuation (pp)',y=NULL,caption='Exploratory associations, not causal effects.')+plot_theme+theme(legend.position='none')
ac <- residual_acf |> filter(spec=='Primary',age_group=='All')
p3 <- ggplot(ac,aes(lag,correlation))+geom_hline(yintercept=0,colour='grey60')+
  geom_line(colour='#0072B2')+geom_point(colour='#0072B2',size=1.5)+facet_wrap(~pathogen,ncol=3)+
  labs(title='Calendar-aligned Pearson residual autocorrelation',x='Lag (weeks)',y='Correlation')+plot_theme
age_colors <- c('0-11 months'='#D55E00','12-59 months'='#009E73','5-17 years'='#0072B2')
p4 <- its_contrasts |> filter(pathogen=='RSV',spec=='Primary',age_group!='All',horizon_weeks==26L) |>
  ggplot(aes(difference_pp,age_group,colour=age_group))+geom_vline(xintercept=0,colour='grey60')+
  geom_pointrange(aes(xmin=lower_pp,xmax=upper_pp),orientation='y')+facet_wrap(~boundary)+
  scale_colour_manual(values=age_colors)+labs(title='RSV age-stratified era contrasts',x='Modeled difference (pp)',y=NULL,
    caption='Separate fits; differences between age groups are not formally tested.')+plot_theme+theme(legend.position='none')
ggsave(file.path(out,'07_01_ITS_FITTED.png'),p1,width=15,height=10,dpi=300)
ggsave(file.path(out,'07_02_ITS_CONTRASTS.png'),p2,width=14,height=6,dpi=300)
ggsave(file.path(out,'07_03_ITS_RESIDUAL_ACF.png'),p3,width=13,height=9,dpi=300)
ggsave(file.path(out,'07_04_RSV_AGE_CONTRASTS.png'),p4,width=13,height=5,dpi=300)

# 08. REVIEW ---------------------------------------------------
print(count(fit_log,usable),n=Inf)
print(filter(fit_log,!usable | message!=''),n=Inf,width=Inf)
print(filter(model_fit,spec=='Primary',age_group=='All'),n=Inf,width=Inf)
print(filter(its_contrasts,spec=='Primary',age_group=='All',horizon_weeks==26L),n=Inf,width=Inf)
cat('Script 07 complete. Review diagnostics before interpreting intervals or p-values.\n')
# END. HAC adjusts covariance, not mean misspecification or confounding.
#==================

its_contrasts |>
  filter(
    pathogen == "RSV",
    age_group == "All",
    boundary == "Recent",
    horizon_weeks == 26
  ) |>
  select(
    spec,
    boundary_date,
    expected_pct,
    continuation_pct,
    difference_pp,
    lower_pp,
    upper_pp,
    p_value
  ) |>
  print(n = Inf, width = Inf)

model_fit |>
  filter(
    age_group == "All",
    spec %in% c(
      "Primary",
      "Harmonic3",
      "EraSeason"
    )
  ) |>
  select(
    pathogen,
    spec,
    deviance_explained,
    mae_pp,
    rmse_pp,
    condition_number
  ) |>
  arrange(pathogen, rmse_pp) |>
  print(n = Inf, width = Inf)
residual_acf |>
  filter(
    age_group == "All",
    lag == 1,
    spec %in% c(
      "Primary",
      "Harmonic3",
      "EraSeason"
    )
  ) |>
  select(pathogen, spec, correlation) |>
  arrange(pathogen, spec) |>
  print(n = Inf, width = Inf)



