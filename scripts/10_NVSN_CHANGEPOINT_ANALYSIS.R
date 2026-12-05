# 10_NVSN_CHANGEPOINT_ANALYSIS.R | v1.0
# Run from project root. Exploratory retrospective change-point detection.
# No intervention dates used in detection; dates used only for comparison.
# No additional packages beyond previous scripts.
library(dplyr)
library(readr)
library(ggplot2)

# 01. Verify frozen data --------------------------------------------------
out <- 'output/changepoint'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
fp <- read_csv('output/multipathogen/00_INPUT_FINGERPRINT.csv', show_col_types=FALSE)
historical <- read_csv(input, show_col_types=FALSE)
stopifnot(nrow(fp)==1L, identical(as.character(fp$md5),unname(tools::md5sum(input))),
          nrow(historical)==47025L, !anyNA(historical$small_denominator),
          anyDuplicated(historical[c('week_date','pathogen','age_group')])==0L)
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
ages <- c('All','0-11 months','12-59 months','5-17 years')
calendar <- seq(min(as.Date(historical$week_date)),max(as.Date(historical$week_date)),by='7 days')
grid <- historical |> filter(age_group %in% ages) |> mutate(week_date=as.Date(week_date),
  raw=if_else(small_denominator,NA_real_,as.numeric(positivity)),
  include_flags=as.numeric(positivity)) |> arrange(pathogen,age_group,week_date)
stopifnot(length(calendar)==475L,nrow(grid)==475L*36L,sum(is.finite(grid$raw))==16395L,
          all(is.na(grid$raw)|between(grid$raw,0,100)))
grid <- grid |> mutate(t=as.numeric(week_date-min(calendar))/7,
  year=as.integer(format(week_date,'%Y')),
  phase=as.numeric(week_date-as.Date(paste0(year,'-01-01')))/as.numeric(as.Date(paste0(year+1L,'-01-01'))-as.Date(paste0(year,'-01-01'))),
  s1=sin(2*pi*phase),c1=cos(2*pi*phase),s2=sin(4*pi*phase),c2=cos(4*pi*phase),
  s3=sin(6*pi*phase),c3=cos(6*pi*phase))
write_csv(tibble(input=input,md5=unname(tools::md5sum(input))),file.path(out,'00_INPUT_FINGERPRINT.csv'))

# 02. Specifications -----------------------------------------------------
# Exact optimal partitioning (unpruned dynamic programming), not PELT.
# Costs: fixed-scale SSE for mean or linear trend; Gaussian profile cost
# for variance-only shifts (center fixed globally); mean+variance cost.
# Penalties are heuristic, NOT calibrated significance thresholds.
# Minimum 26 calendar weeks and 80% observed in EACH segment; no imputation.
# Missing weeks retained; a split needs observations on both adjacent weeks.
# Seasonal adjustment is fixed annual Fourier regression without era terms.
# AR1 innovations are sensitivity only; may attenuate persistent shifts.
specs <- tibble::tribble(
  ~spec,~signal,~cost,~algorithm,~min_weeks,~penalty_mult,
  'Primary','seasonal2','mean','Optimal',26L,3,
  'LowerPenalty','seasonal2','mean','Optimal',26L,1.5,
  'HigherPenalty','seasonal2','mean','Optimal',26L,6,
  'Min52','seasonal2','mean','Optimal',52L,3,
  'Harmonic3','seasonal3','mean','Optimal',26L,3,
  'IncludeFlags','seasonal_flags','mean','Optimal',26L,3,
  'AR1','innovation','mean','Optimal',26L,3,
  'Raw','raw','mean','Optimal',26L,3,
  'Binary','seasonal2','mean','Binary',26L,3,
  'Variance','seasonal2','variance','Optimal',26L,3,
  'MeanVariance','seasonal2','meanvariance','Optimal',26L,3,
  'Trend','seasonal2','trend','Optimal',26L,3)
coverage <- .8
write_csv(specs |> mutate(min_coverage=coverage),file.path(out,'01_SPECIFICATIONS.csv'))

# 03. Prepare signals ----------------------------------------------------
filter_season <- function(d,y,harmonics=2L) {
  ok <- is.finite(y)
  z <- d[ok,]; z$y <- y[ok]
  f <- if(harmonics==2L) y~s1+c1+s2+c2 else y~s1+c1+s2+c2+s3+c3
  fit <- lm(f,data=z)
  if(fit$rank!=length(coef(fit))) stop('Seasonal model rank deficient')
  ans <- rep(NA_real_,nrow(d)); ans[ok] <- residuals(fit); ans
}
series_list <- list(); adjustment_log <- list()
for(p in pathogens) for(a in ages) {
  d <- grid |> filter(pathogen==p,age_group==a) |> arrange(week_date)
  stopifnot(identical(d$week_date,calendar))
  for(method in c('seasonal2','seasonal3','seasonal_flags')) {
    y <- if(method=='seasonal_flags') d$include_flags else d$raw
    r <- tryCatch(filter_season(d,y,if(method=='seasonal3') 3L else 2L),error=function(e)e)
    ok <- !inherits(r,'error')
    d[[method]] <- if(ok) r else rep(NA_real_,nrow(d))
    adjustment_log[[length(adjustment_log)+1L]] <- tibble(pathogen=p,age_group=a,method=method,usable=ok,message=if(ok) '' else conditionMessage(r))
  }
  prev <- c(NA_real_,head(d$seasonal2,-1)); valid <- is.finite(prev)&is.finite(d$seasonal2)
  rho <- if(sum(valid)>=26 && sum(prev[valid]^2)>0) sum(prev[valid]*d$seasonal2[valid])/sum(prev[valid]^2) else NA_real_
  rho <- max(-.95,min(.95,rho)); d$innovation <- d$seasonal2-rho*prev; d$rho <- rho
  series_list[[paste(p,a,sep='|')]] <- d
}
series <- bind_rows(series_list); adjustment_log <- bind_rows(adjustment_log)
write_csv(adjustment_log,file.path(out,'02_ADJUSTMENT_LOG.csv'))
write_csv(series |> select(pathogen,age_group,week_date,raw,include_flags,seasonal2,seasonal3,seasonal_flags,innovation,rho),file.path(out,'03_SIGNALS.csv'))

# 04. Segment cost matrix (vectorized by segment end) ---------------------
# Start/end indexes refer to exact calendar positions. Trim unavailable
# edges only. Internal gaps never compressed. Use standardized signal
# for dimensionless costs; use original pp units for reporting.
make_cost <- function(y,min_weeks,kind) {
  n <- length(y); ok <- is.finite(y); z <- y; z[!ok] <- 0; t <- seq_len(n)/52
  cs <- function(x) c(0,cumsum(x))
  N <- cs(as.numeric(ok)); Y <- cs(z); YY <- cs(z^2)
  T <- cs(t*ok); TT <- cs(t^2*ok); TY <- cs(t*z)
  C <- matrix(Inf,n,n)
  for(j in seq.int(min_weeks,n)) {
    i <- seq_len(j-min_weeks+1L); m <- N[j+1L]-N[i]; len <- j-i+1L
    eligible <- m>=ceiling(coverage*len) & m>=3 & ok[i] & ok[j]
    i <- i[eligible]; m <- m[eligible]; if(!length(i)) next
    sy <- Y[j+1L]-Y[i]; syy <- YY[j+1L]-YY[i]
    sse <- pmax(syy-sy^2/m,0)
    if(kind=='trend') {
      st <- T[j+1L]-T[i]; stt <- TT[j+1L]-TT[i]-st^2/m
      sty <- TY[j+1L]-TY[i]-st*sy/m
      sse <- pmax(sse-sty^2/pmax(stt,1e-12),0)
    }
    # Fixed floor in standardized variance units prevents log(0).
    value <- if(kind=='variance') m*log(pmax(syy/m,0.01)) else if(kind=='meanvariance') m*log(pmax(sse/m,0.01)) else sse
    C[cbind(i,rep(j,length(i)))] <- value
  }
  C
}

# 05. Exact optimal partitioning and greedy binary sensitivity ------------
optimal <- function(C,penalty) {
  n <- nrow(C); F <- rep(Inf,n+1L); prev <- rep(NA_integer_,n); F[1] <- -penalty
  for(j in seq_len(n)) {
    i <- seq_len(j); v <- F[i]+C[cbind(i,rep(j,j))]+penalty
    k <- which.min(v)
    if(length(k) && is.finite(v[k])) { F[j+1L] <- v[k]; prev[j] <- k-1L }
  }
  if(!is.finite(F[n+1L])) stop('No eligible complete partition')
  ends <- n; j <- n
  while(prev[j]>0L) { j <- prev[j]; ends <- c(j,ends) }
  ends
}
binary <- function(C,penalty) {
  n <- nrow(C); if(!is.finite(C[1,n])) stop('No eligible full segment for binary method')
  ends <- n
  repeat {
    starts <- c(1L,head(ends,-1L)+1L); best <- penalty; split <- NA_integer_
    for(k in seq_along(ends)) {
      i <- starts[k]; j <- ends[k]; if(j<=i) next
      q <- i:(j-1L); gain <- C[i,j]-C[cbind(rep(i,length(q)),q)]-C[cbind(q+1L,rep(j,length(q)))]; idx <- which.max(gain)
      if(length(idx)&&is.finite(gain[idx])&&gain[idx]>best) {best <- gain[idx]; split <- q[idx]}
    }
    if(is.na(split)) break
    ends <- sort(c(ends,split))
  }
  ends
}

# 06. Run all series and specifications ----------------------------------
fit_rows <- list(); segment_rows <- list(); cp_rows <- list()
for(p in pathogens) for(a in ages) {
  d <- series_list[[paste(p,a,sep='|')]]
  for(k in seq_len(nrow(specs))) {
    sp <- specs[k,]; y <- d[[sp$signal]]; ok <- which(is.finite(y)); nobs <- length(ok)
    result <- tryCatch({
      if(nobs<sp$min_weeks || !is.finite(sd(y[ok])) || sd(y[ok])<=0) stop('Insufficient or constant observations')
      idx <- seq.int(min(ok),max(ok)); v <- y[idx]; z <- (v-mean(v,na.rm=TRUE))/sd(v,na.rm=TRUE)
      C <- make_cost(z,sp$min_weeks,sp$cost)
      # Inflate mean/trend penalties for positive adjacent-week dependence.
      # Cap at 5: sensitivity heuristic, not formal autocorrelation correction.
      lag1 <- suppressWarnings(cor(head(z,-1),tail(z,-1),use='complete.obs'))
      if(!is.finite(lag1)) lag1 <- 0
      inflation <- if(sp$cost %in% c('mean','trend')) min(5,(1+max(0,lag1))/(1-max(0,min(.99,lag1)))) else 1
      penalty <- sp$penalty_mult*log(nobs)*inflation
      ends <- if(sp$algorithm=='Optimal') optimal(C,penalty) else binary(C,penalty)
      starts <- c(1L,head(ends,-1L)+1L)
      stopifnot(tail(ends,1)==length(idx),all(is.finite(C[cbind(starts,ends)])))
      seg <- bind_rows(lapply(seq_along(ends),function(j) {
        ii <- idx[starts[j]:ends[j]]; good <- is.finite(y[ii]); xx <- y[ii][good]; tt <- d$t[ii][good]/52
        tibble(segment=j,start_date=d$week_date[min(ii)],end_date=d$week_date[max(ii)],calendar_weeks=length(ii),eligible=sum(good),coverage=mean(good),mean_signal=mean(xx),sd_signal=sd(xx),slope_pp_year=unname(coef(lm(xx~tt))[2]),mean_raw_pct=if(any(is.finite(d$raw[ii]))) mean(d$raw[ii],na.rm=TRUE) else NA_real_)
      }))
      list(seg=seg,penalty=penalty,lag1=lag1,inflation=inflation)
    },error=function(e)e)
    usable <- !inherits(result,'error')
    fit_rows[[length(fit_rows)+1L]] <- tibble(pathogen=p,age_group=a,spec=sp$spec,usable=usable,nobs=nobs,n_changes=if(usable) nrow(result$seg)-1L else NA_integer_,penalty=if(usable) result$penalty else NA_real_,lag1=if(usable) result$lag1 else NA_real_,inflation=if(usable) result$inflation else NA_real_,message=if(usable) '' else conditionMessage(result))
    if(!usable) next
    seg <- result$seg |> mutate(pathogen=p,age_group=a,spec=sp$spec,.before=1)
    segment_rows[[length(segment_rows)+1L]] <- seg
    if(nrow(seg)>1L) {
      cp_rows[[length(cp_rows)+1L]] <- seg |> mutate(change_date=start_date,previous_mean=lag(mean_signal),mean_difference_pp=mean_signal-previous_mean,previous_sd=lag(sd_signal),sd_difference_pp=sd_signal-previous_sd,slope_difference_pp_year=slope_pp_year-lag(slope_pp_year)) |> filter(segment>1L) |> select(pathogen,age_group,spec,change_date,previous_mean,mean_signal,mean_difference_pp,previous_sd,sd_signal,sd_difference_pp,slope_difference_pp_year)
    }
  }
}
fit_log <- bind_rows(fit_rows); segments <- bind_rows(segment_rows)
empty_cp <- tibble(pathogen=character(),age_group=character(),spec=character(),change_date=as.Date(character()),previous_mean=double(),mean_signal=double(),mean_difference_pp=double(),previous_sd=double(),sd_signal=double(),sd_difference_pp=double(),slope_difference_pp_year=double())
changepoints <- bind_rows(c(list(empty_cp),cp_rows))
stopifnot(nrow(fit_log)==36L*nrow(specs),sum(fit_log$n_changes,na.rm=TRUE)==nrow(changepoints))
write_csv(fit_log,file.path(out,'04_FIT_LOG.csv'))
write_csv(segments,file.path(out,'05_SEGMENTS.csv'))
write_csv(changepoints,file.path(out,'06_CHANGEPOINTS.csv'))

# 07. Sensitivity agreement and comparison with predefined dates ----------
# Agreement within +/- 4 weeks; no p-values or independent replication claim.
# Denominator excludes unavailable specifications. Only comparable mean
# cost variants count toward agreement (exclude raw, AR1 and other costs).
comparators <- c('LowerPenalty','HigherPenalty','Min52','Harmonic3','IncludeFlags','Binary')
primary_cp <- changepoints |> filter(spec=='Primary')
support <- list()
for(i in seq_len(nrow(primary_cp))) {
  r <- primary_cp[i,]; available <- fit_log |> filter(pathogen==r$pathogen,age_group==r$age_group,spec %in% comparators,usable) |> pull(spec)
  matches <- changepoints |> filter(pathogen==r$pathogen,age_group==r$age_group,spec %in% available,abs(as.numeric(change_date-r$change_date))/7<=4) |> distinct(spec) |> pull(spec)
  support[[i]] <- r |> mutate(sensitivity_available=length(available),sensitivity_matching=length(matches),agreement=if(length(available)) length(matches)/length(available) else NA_real_,matching_specs=paste(matches,collapse=';'))
}
stability <- bind_rows(c(list(primary_cp[0,] |> mutate(sensitivity_available=integer(),sensitivity_matching=integer(),agreement=double(),matching_specs=character())),support))
boundaries <- tibble(boundary=c('Disruption','Resurgence','Recent'),boundary_date=as.Date(c('2020-03-07','2021-07-03','2023-07-01')))
boundary_rows <- list()
for(p in pathogens) for(a in ages) for(j in seq_len(nrow(boundaries))) {
  b <- boundaries[j,]; v <- primary_cp |> filter(pathogen==p,age_group==a)
  if(p=='SARS-CoV-2' && b$boundary=='Disruption') v <- v[0,]
  delta <- as.numeric(v$change_date-b$boundary_date)/7
  k <- if(length(delta)) which.min(abs(delta)) else integer()
  boundary_rows[[length(boundary_rows)+1L]] <- tibble(pathogen=p,age_group=a,boundary=b$boundary,boundary_date=b$boundary_date,nearest_change=if(length(k)) v$change_date[k] else as.Date(NA_character_),offset_weeks=if(length(k)) delta[k] else NA_real_,within_4_weeks=if(length(k)) abs(delta[k])<=4 else NA,reason=if(p=='SARS-CoV-2'&&b$boundary=='Disruption') 'No pre-pandemic baseline' else if(!length(k)) 'No primary change detected or model unavailable' else '')
}
boundary_comparison <- bind_rows(boundary_rows)
write_csv(stability,file.path(out,'07_SENSITIVITY_AGREEMENT.csv'))
write_csv(boundary_comparison,file.path(out,'08_BOUNDARY_COMPARISON.csv'))
write_csv(fit_log |> filter(!usable),file.path(out,'09_UNAVAILABLE_MODELS.csv'))

# 08. Figures ------------------------------------------------------------
save_plot <- function(p,name,w=12,h=8) ggsave(file.path(out,name),p,width=w,height=h,dpi=300,bg='white')
base_theme <- theme_bw(base_size=12)+theme(panel.grid.minor=element_blank(),legend.position='bottom')
plot_series <- function(d,cp,title) ggplot(d,aes(week_date,seasonal2))+geom_hline(yintercept=0,colour='grey70')+geom_line(colour='#0072B2',linewidth=.45,na.rm=TRUE)+geom_vline(data=cp,aes(xintercept=change_date),colour='#D55E00',linetype=2)+labs(title=title,x=NULL,y='Seasonal residual (pp)')+base_theme
save_plot(plot_series(filter(series,age_group=='All'),filter(primary_cp,age_group=='All'),'Data-driven mean changes: all ages')+facet_wrap(~pathogen,scales='free_y',ncol=3),'10_01_MULTIPATHOGEN.png')
save_plot(ggplot(filter(primary_cp,age_group=='All'),aes(change_date,pathogen))+geom_point(colour='#0072B2',size=2.5)+geom_vline(data=boundaries,aes(xintercept=boundary_date),linetype=2,colour='grey50')+scale_x_date(limits=range(calendar))+labs(title='Primary change-point timeline',x=NULL,y=NULL)+base_theme,'10_02_TIMELINE.png',12,6)
save_plot(plot_series(filter(series,pathogen=='RSV'),filter(primary_cp,pathogen=='RSV'),'RSV change points by age')+facet_wrap(~age_group,scales='free_y',ncol=2),'10_03_RSV_AGE.png')
save_plot(ggplot(filter(fit_log,age_group=='All'),aes(spec,pathogen,fill=n_changes))+geom_tile(colour='white')+geom_text(aes(label=ifelse(usable,n_changes,'NA')),size=3)+scale_fill_viridis_c(na.value='grey85')+labs(title='Number of detected changes by specification',x=NULL,y=NULL,fill='Changes')+base_theme+theme(axis.text.x=element_text(angle=45,hjust=1)),'10_04_SENSITIVITY.png',13,7)
save_plot(ggplot(filter(boundary_comparison,age_group=='All',!is.na(offset_weeks)),aes(offset_weeks,pathogen,colour=boundary))+geom_vline(xintercept=0,linetype=2)+geom_point(size=2.5,position=position_dodge(width=.5))+labs(title='Nearest primary change relative to predefined boundary',x='Offset (weeks)',y=NULL)+base_theme,'10_05_BOUNDARY_COMPARISON.png',12,6)
save_plot(ggplot(filter(segments,spec=='Primary',age_group=='All'),aes(x=start_date,xend=end_date,y=mean_raw_pct,yend=mean_raw_pct))+geom_segment(linewidth=2,colour='#0072B2')+facet_wrap(~pathogen,scales='free_y',ncol=3)+labs(title='Observed mean positivity within detected segments',x=NULL,y='Mean weekly positivity (%)')+base_theme,'10_06_SEGMENT_POSITIVITY.png')
writeLines(c('Exploratory retrospective segmentation; no calibrated change-point p-values or confidence intervals.', 'Exact optimal partitioning, not PELT; greedy binary segmentation is a sensitivity.', 'Seasonal filter estimated on full history; may absorb structural changes. Not for prospective forecasting.', 'Penalties, minimum coverage and autocorrelation inflation are heuristic; agreement is not statistical replication.', 'Variance-only cost fixes global standardized center; mean changes may also drive variance results.', 'Boundaries compared after detection, not causal tests. Report dates as first week of new segment.', 'Weekly positivity is not incidence; unweighted observations, no testing denominators.', 'No imputation; missing weeks preserved, splits require adjacent observed weeks.'),file.path(out,'10_INTERPRETATION_NOTES.txt'))
capture.output(sessionInfo(),file=file.path(out,'11_SESSION_INFO.txt'))
print(fit_log |> count(spec,usable),n=Inf)
print(primary_cp |> filter(age_group=='All'),n=Inf,width=Inf)
message('Script 10 complete. Review output/changepoint before interpretation.')


#-===============

fit_log |>
  group_by(spec) |>
  summarise(
    total_models = n(),
    models_with_changes = sum(n_changes > 0),
    total_changes = sum(n_changes),
    .groups = "drop"
  ) |>
  arrange(desc(total_changes)) |>
  print(n = Inf)

print(
  primary_cp,
  n = Inf,
  width = Inf
)


fit_log |>
  filter(
    age_group == "All",
    spec %in% c(
      "Primary",
      "LowerPenalty",
      "HigherPenalty"
    )
  ) |>
  print(n = Inf, width = Inf)



changepoints |>
  filter(
    pathogen == "RSV",
    spec %in% c(
      "Primary",
      "LowerPenalty",
      "AR1",
      "Trend",
      "Harmonic3"
    )
  ) |>
  arrange(age_group, spec, change_date) |>
  print(n = Inf, width = Inf)


print(
  stability,
  n = Inf,
  width = Inf
)






