# 08_NVSN_AGE_INTERACTION_ANALYSIS.R | v1.1 — targeted correction; original outputs preserved
# Joint age-specific segmented fractional-logit models, NVSN ARI.
# Run from repository root. Earlier outputs remain unchanged.
library(dplyr)
library(readr)
library(ggplot2)

# 01. Input and snapshot verification
out <- 'output/age_interaction_v1_1'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create('models', showWarnings=FALSE)
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
historical <- read_csv(input, show_col_types=FALSE)
fp <- read_csv('output/interrupted_time_series/00_INPUT_FINGERPRINT.csv', show_col_types=FALSE)
stopifnot(nrow(fp)==1L, identical(as.character(fp$md5), unname(tools::md5sum(input))),
          nrow(historical)==47025L, !anyNA(historical$small_denominator),
          anyDuplicated(historical[c('week_date','pathogen','age_group')])==0)
ages <- c('0-11 months','12-59 months','5-17 years')
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
origin <- min(as.Date(historical$week_date))
grid <- historical |> filter(age_group %in% ages) |>
  mutate(week_date=as.Date(week_date), age_group=factor(age_group,levels=ages),
         time=as.numeric(week_date-origin)/7, proportion=positivity/100,
         yr=as.integer(format(week_date,'%Y')),
         phase=as.numeric(week_date-as.Date(paste0(yr,'-01-01')))/
           as.numeric(as.Date(paste0(yr+1L,'-01-01'))-as.Date(paste0(yr,'-01-01'))))
stopifnot(sum(!is.na(grid$proportion)&!grid$small_denominator)==12251L,
          all(is.na(grid$proportion)|between(grid$proportion,0,1)),
          all(grid$time==floor(grid$time)),setequal(unique(grid$pathogen),pathogens))
write_csv(tibble(input=input,md5=unname(tools::md5sum(input))),file.path(out,'00_INPUT_FINGERPRINT.csv'))

# 02. Specifications. Primary model allows age-specific slopes and seasons.
# Reduced model shares interruption effects on logit scale, not pp scale.
# Common-slope model avoids extrapolating separate segment slopes.
# Sensitivity: age-specific era seasons, flags, HAC bandwidths, later RSV boundary.
specs <- tibble(spec=c('Primary','SharedChanges','CommonSlope','EraSeason','IncludeFlags','HAC4','HAC12','HAC26','RSV_Oct2023'),
                bandwidth=c(8L,8L,8L,8L,8L,4L,12L,26L,8L))
write_csv(specs,file.path(out,'01_SPECIFICATIONS.csv'))
base_dates <- as.Date(c('2020-03-07','2021-07-03','2023-07-01'))
labels <- c('Disruption','Resurgence','Recent')

# 03. Design and covariance helpers
make_design <- function(d, breaks, spec) {
  d$t_year <- d$time/52
  for(j in seq_along(breaks)) {
    b <- as.numeric(breaks[j]-origin)/7
    d[[paste0('level',j)]] <- as.numeric(d$time>=b)
    d[[paste0('slope',j)]] <- pmax(d$time-b,0)/52
  }
  for(h in 1:2) {
    d[[paste0('sin',h)]] <- sin(2*pi*h*d$phase)
    d[[paste0('cos',h)]] <- cos(2*pi*h*d$phase)
  }
  if(spec=='EraSeason') for(j in seq_along(breaks)) for(h in 1:2) {
    d[[paste0('ls',j,'_',h)]] <- d[[paste0('level',j)]]*d[[paste0('sin',h)]]
    d[[paste0('lc',j,'_',h)]] <- d[[paste0('level',j)]]*d[[paste0('cos',h)]]
  }
  d
}
# Sum scores within each calendar week FIRST: preserves cross-age covariance.
# Use exact calendar lags, never compress missing weeks. Equal row weights.
week_hac <- function(fit,time,bw) {
  X <- model.matrix(fit); mu <- fitted(fit)
  # Do not use a generalized inverse to force unidentified effects.
  H <- crossprod(X,X*(mu*(1-mu)))
  if(!is.finite(rcond(H))||rcond(H)<.Machine$double.eps) stop('HAC bread is computationally singular; covariance unavailable')
  B <- solve(H)
  S <- rowsum(X*as.numeric(fit$y-mu),group=time,reorder=TRUE)
  tt <- as.numeric(rownames(S)); meat <- crossprod(S)
  for(l in seq_len(bw)) {
    ix <- which(!is.na(match(tt-l,tt))); jx <- match(tt[ix]-l,tt)
    if(length(ix)) { G <- crossprod(S[ix,,drop=FALSE],S[jx,,drop=FALSE]); meat <- meat+(1-l/(bw+1))*(G+t(G)) }
  }
  V <- B%*%meat%*%B * length(tt)/(length(tt)-1)
  V <- (V+t(V))/2
  if(any(!is.finite(V)) || min(eigen(V,symmetric=TRUE,only.values=TRUE)$values) < -1e-7*max(1,max(abs(V)))) stop('Invalid HAC covariance')
  V
}
# Compute a joint Wald test without silently dropping unidentified directions.
wald <- function(b,V) {
  if(!length(b)) return(c(stat=NA_real_,df=0,p=NA_real_))
  if(any(!is.finite(b))||any(!is.finite(V))) return(c(stat=NA_real_,df=length(b),p=NA_real_))
  e <- eigen((V+t(V))/2,symmetric=TRUE)
  if(max(e$values)<=0||min(e$values)<=max(e$values)*1e-10) return(c(stat=NA_real_,df=length(b),p=NA_real_))
  z <- crossprod(e$vectors,b); q <- sum(z^2/e$values)
  c(stat=q,df=length(b),p=pchisq(q,length(b),lower.tail=FALSE))
}
# Delta-method interval: leave unbounded Wald intervals visible and flag.
contrast_stats <- function(est,g,V) {
  var <- as.numeric(crossprod(g,V%*%g)); se <- if(is.finite(var)&&var>=0) sqrt(var) else NA_real_
  tibble(difference_pp=est,se_pp=se,lower_pp=est-1.96*se,upper_pp=est+1.96*se,
         p_value=if(is.finite(se)&&se>0) 2*pnorm(-abs(est/se)) else NA_real_)
}

# 04. Fit one joint model; compute age contrasts and pairwise differences.
fit_joint <- function(p,sp,bw,status) {
  breaks <- base_dates; lab <- labels
  if(sp=='RSV_Oct2023') breaks[3] <- as.Date('2023-10-07')
  if(p=='SARS-CoV-2') {breaks <- breaks[-1];lab <- lab[-1]}
  d <- grid |> filter(pathogen==p,!is.na(proportion),sp=='IncludeFlags'|!small_denominator) |> arrange(time,age_group)
  d <- make_design(d,breaks,sp)
  d$segment <- findInterval(as.numeric(d$week_date),as.numeric(breaks))+1L
  counts <- table(d$age_group,factor(d$segment,levels=seq_len(length(breaks)+1L)))
  if(any(counts<26)) stop('Insufficient age-specific segment coverage')
  season_terms <- grep('^(sin|cos)',names(d),value=TRUE)
  changes <- grep('^(level|slope|ls[0-9]|lc[0-9])',names(d),value=TRUE)
  if(sp=='CommonSlope') changes <- grep('^level',changes,value=TRUE)
  rhs <- if(sp=='SharedChanges') paste0('age_group*(',paste(c('t_year',season_terms),collapse='+'),')+',paste(changes,collapse='+')) else
    paste0('age_group*(',paste(c('t_year',season_terms,changes),collapse='+'),')')
  fit <- glm(as.formula(paste('proportion~',rhs)),data=d,family=quasibinomial('logit'),control=glm.control(maxit=100))
  status$glm_converged <- isTRUE(fit$converged)
  X <- model.matrix(fit); beta <- coef(fit)
  if(!fit$converged||fit$rank<ncol(X)||any(!is.finite(beta))) stop('Nonconvergence or rank deficiency')
  V <- week_hac(fit,d$time,bw)
  status$hac_available <- TRUE
  fit_table <- tibble(pathogen=p,spec=sp,n=nrow(d),weeks=n_distinct(d$time),rank=fit$rank,
                      condition_number=kappa(X),deviance_explained=1-fit$deviance/fit$null.deviance,
                      rmse_pp=sqrt(mean((d$positivity-100*fitted(fit))^2)),min_segment_weeks=min(counts))
  pred <- tibble(pathogen=p,spec=sp,age_group=d$age_group,week_date=d$week_date,observed_pct=d$positivity,fitted_pct=100*fitted(fit))
  residual <- residuals(fit,type='pearson')
  acf <- bind_rows(lapply(ages,function(a) {
    ix <- which(d$age_group==a); tt <- d$time[ix]; rr <- residual[ix]
    bind_rows(lapply(1:26,function(l) {
      i <- which(!is.na(match(tt-l,tt))); j <- match(tt[i]-l,tt)
      tibble(pathogen=p,spec=sp,age_group=a,lag=l,pairs=length(i),correlation=if(length(i)>2&&sd(rr[i])>0&&sd(rr[j])>0) cor(rr[i],rr[j]) else NA_real_)
    }))
  }))
  global <- list(); contrasts <- list(); pairs <- list(); global_pp <- list(); audit <- list()
  # Omnibus logit-scale interaction at each boundary.
  for(j in seq_along(breaks)) {
    terms_j <- c(paste0('level',j),paste0('slope',j),grep(paste0('^l[sc]',j,'_'),changes,value=TRUE))
    ix <- which(grepl(':',names(beta)) & vapply(strsplit(names(beta),':',fixed=TRUE),function(z) any(z %in% terms_j),logical(1)))
    w <- wald(beta[ix],V[ix,ix,drop=FALSE])
    global[[j]] <- tibble(pathogen=p,spec=sp,boundary=lab[j],statistic=w[1],df=w[2],p_value=w[3],test_status=if(!length(ix)) "Not applicable: shared logit changes" else if(is.na(w[3])) "Not estimable: Wald covariance" else "Estimable")
    # Evaluate 26-week point and first 52-week seasonal-cycle average.
    # Require all target calendar weeks in study span, before next boundary;
    # modeled grid may include excluded weeks, explicitly audited below.
    for(window in c('Week26','Cycle52')) {
      dates <- breaks[j]+7L*(if(window=='Week26') 26L else 0:51)
      # Audit each age BEFORE calculating any contrasts. Joint comparisons
      # require the same target calendar grid and adequate coverage for all ages.
      coverage <- bind_rows(lapply(ages,function(a) {
        z <- grid |> filter(pathogen==p,age_group==a,week_date %in% dates)
        tibble(age_group=a, observed_weeks=nrow(z),
               eligible_weeks=sum(!is.na(z$proportion)&(sp=='IncludeFlags'|!z$small_denominator)))
      }))
      outside <- max(dates)>max(d$week_date)||(j<length(breaks)&&max(dates)>=breaks[j+1])
      coverage <- coverage |> mutate(pathogen=p,spec=sp,boundary=lab[j],window=window,
        target_weeks=length(dates),start=min(dates),end=max(dates),
        coverage_status=case_when(outside ~ 'Outside segment or observed follow-up',
          observed_weeks!=target_weeks ~ 'Incomplete calendar grid',
          eligible_weeks<ceiling(.9*target_weeks) ~ 'Below 90% eligible coverage',
          TRUE ~ 'Eligible'))
      all_ok <- all(coverage$coverage_status=='Eligible')
      coverage$joint_status <- if(all_ok) 'Eligible' else 'Unavailable: at least one age or target window ineligible'
      audit[[length(audit)+1L]] <- coverage
      if(!all_ok) next
      effects <- numeric(3); grads <- matrix(NA_real_,3,length(beta)); ok <- TRUE
      for(i in seq_along(ages)) {
        z <- grid |> filter(pathogen==p,age_group==ages[i],week_date %in% dates) |> arrange(week_date)
        if(nrow(z)!=length(dates)) {ok<-FALSE;break}
        eligible <- sum(!is.na(z$proportion)&(sp=='IncludeFlags'|!z$small_denominator))
        if(eligible<ceiling(.9*length(dates))) {ok<-FALSE;break}
        z <- make_design(z,breaks,sp); cf <- z
        cf[[paste0('level',j)]] <- 0;cf[[paste0('slope',j)]] <- 0
        if(sp=='EraSeason') cf[grep(paste0('^l[sc]',j,'_'),names(cf),value=TRUE)] <- 0
        A <- model.matrix(delete.response(terms(fit)),z,contrasts.arg=fit$contrasts,xlev=fit$xlevels)
        C <- model.matrix(delete.response(terms(fit)),cf,contrasts.arg=fit$contrasts,xlev=fit$xlevels)
        A <- A[,names(beta),drop=FALSE]; C <- C[,names(beta),drop=FALSE]
        p1 <- as.numeric(plogis(A%*%beta));p0 <- as.numeric(plogis(C%*%beta))
        effects[i] <- 100*mean(p1-p0);grads[i,] <- 100*colMeans(A*(p1*(1-p1))-C*(p0*(1-p0)))
        contrasts[[length(contrasts)+1L]] <- bind_cols(tibble(pathogen=p,spec=sp,boundary=lab[j],window=window,age_group=ages[i],start=min(dates),end=max(dates),eligible_weeks=eligible,target_weeks=length(dates),expected_pct=100*mean(p1),continuation_pct=100*mean(p0)),contrast_stats(effects[i],grads[i,],V))
      }
      if(!ok) next
      L <- rbind(c(1,0,-1),c(0,1,-1)); G <- L%*%grads
      w <- wald(as.numeric(L%*%effects),G%*%V%*%t(G))
      global_pp[[length(global_pp)+1L]] <- tibble(pathogen=p,spec=sp,boundary=lab[j],window=window,statistic=w[1],df=w[2],p_value=w[3])
      for(k in list(c(1,2),c(1,3),c(2,3))) {
        pairs[[length(pairs)+1L]] <- bind_cols(tibble(pathogen=p,spec=sp,boundary=lab[j],window=window,age1=ages[k[1]],age2=ages[k[2]]),contrast_stats(effects[k[1]]-effects[k[2]],grads[k[1],]-grads[k[2],],V))
      }
    }
  }
  list(fit=fit,V=V,fit_table=fit_table,pred=pred,acf=acf,global=bind_rows(global),contrasts=bind_rows(contrasts),pairs=bind_rows(pairs),global_pp=bind_rows(global_pp),audit=bind_rows(audit))
}

# 05. Run models with explicit warning/error log (73 planned fits).
results <- list(); logs <- list()
for(p in pathogens) for(i in seq_len(nrow(specs))) {
  sp <- specs$spec[i]; if(sp=='RSV_Oct2023'&&p!='RSV') next
  key <- paste(p,sp,sep='__'); warnings <- character(); error <- ''
  status <- new.env(parent=emptyenv()); status$glm_converged <- FALSE; status$hac_available <- FALSE
  cat('Fitting:',key,'\n')
  obj <- tryCatch(withCallingHandlers(fit_joint(p,sp,specs$bandwidth[i],status),warning=function(w) {warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e){error <<- conditionMessage(e);NULL})
  logs[[key]] <- tibble(pathogen=p,spec=sp,glm_converged=status$glm_converged,hac_available=status$hac_available,usable=!is.null(obj),message=paste(c(error,warnings)[nzchar(c(error,warnings))],collapse=' | '))
  if(!is.null(obj)) results[[key]] <- obj
}
fit_log <- bind_rows(logs);write_csv(fit_log,file.path(out,'02_FIT_LOG.csv'))
if(!length(results)) stop('No usable models; see fit log')
model_fit <- bind_rows(lapply(results,`[[`,'fit_table'))
predictions <- bind_rows(lapply(results,`[[`,'pred'))
residual_acf <- bind_rows(lapply(results,`[[`,'acf'))
interaction_tests <- bind_rows(lapply(results,`[[`,'global'))
age_contrasts <- bind_rows(lapply(results,`[[`,'contrasts'))
pairwise_contrasts <- bind_rows(lapply(results,`[[`,'pairs'))
pp_interaction_tests <- bind_rows(lapply(results,`[[`,'global_pp'))
coverage_audit <- bind_rows(lapply(results,`[[`,'audit'))
# Include explicit status for failed fits and the unavailable SARS-CoV-2 boundary.
failed_audit <- fit_log |> filter(!usable) |> select(pathogen,spec,message)
write_csv(coverage_audit,file.path(out,'11_CONTRAST_COVERAGE_AUDIT.csv'))
write_csv(failed_audit,file.path(out,'12_UNAVAILABLE_MODEL_SPECIFICATIONS.csv'))
# A full planned grid makes missing or non-estimable omnibus tests visible.
planned <- merge(fit_log[c('pathogen','spec','usable')],expand.grid(boundary=labels,window=c('Week26','Cycle52'),stringsAsFactors=FALSE),by=NULL)
contrast_availability <- as_tibble(planned) |> left_join(pp_interaction_tests |> select(pathogen,spec,boundary,window,p_value),by=c('pathogen','spec','boundary','window')) |>
  left_join(coverage_audit |> distinct(pathogen,spec,boundary,window,joint_status),by=c('pathogen','spec','boundary','window')) |>
  mutate(status=case_when(pathogen=='SARS-CoV-2' & boundary=='Disruption' ~ 'No pre-pandemic baseline', !usable ~ 'Model or covariance unavailable', !is.na(p_value) ~ 'Estimable', joint_status=='Eligible' ~ 'Wald test not estimable', TRUE ~ 'Target coverage or follow-up insufficient'))
write_csv(contrast_availability,file.path(out,'13_CONTRAST_AVAILABILITY.csv'))
# BH families: primary cycle-average omnibus pp tests and primary pairwise
# cycle-average tests separately; logit-scale and point contrasts exploratory.
pp_interaction_tests$p_bh <- NA_real_
ix <- which(pp_interaction_tests$spec=='Primary' & pp_interaction_tests$window=='Cycle52')
pp_interaction_tests$p_bh[ix] <- p.adjust(pp_interaction_tests$p_value[ix],'BH')
pairwise_contrasts$p_bh <- NA_real_
ix <- which(pairwise_contrasts$spec=='Primary' & pairwise_contrasts$window=='Cycle52')
pairwise_contrasts$p_bh[ix] <- p.adjust(pairwise_contrasts$p_value[ix],'BH')
# Pairwise pp differences range [-200,200]; do not clip Wald intervals.
# Flag nonfinite uncertainty separately; a wide interval is not a valid bounded CI.
pairwise_contrasts <- pairwise_contrasts |> mutate(wide_interval=lower_pp < -200 | upper_pp > 200, uncertainty_status=case_when(!is.finite(se_pp)|se_pp<=0 ~ "Not estimable",wide_interval ~ "Unstable Wald interval",TRUE ~ "Nominal HAC interval"))
age_contrasts <- age_contrasts |> mutate(wide_interval=lower_pp < -100 | upper_pp > 100, uncertainty_status=case_when(!is.finite(se_pp)|se_pp<=0 ~ "Not estimable",wide_interval ~ "Unstable Wald interval",TRUE ~ "Nominal HAC interval"))
write_csv(model_fit,file.path(out,'03_MODEL_FIT.csv'))
write_csv(interaction_tests,file.path(out,'04_LOGIT_INTERACTION_TESTS.csv'))
write_csv(age_contrasts,file.path(out,'05_AGE_CONTRASTS.csv'))
write_csv(pairwise_contrasts,file.path(out,'06_PAIRWISE_CONTRASTS.csv'))
write_csv(pp_interaction_tests,file.path(out,'07_PP_INTERACTION_TESTS.csv'))
write_csv(residual_acf,file.path(out,'08_RESIDUAL_ACF.csv'))
write_csv(predictions,file.path(out,'09_FITTED_POSITIVITY.csv'))
saveRDS(lapply(results,function(x) x[c('fit','V')]),'models/NVSN_AGE_INTERACTION_08_V1_1.rds')
writeLines(capture.output(sessionInfo()),file.path(out,'10_SESSION_INFO.txt'))

# 06. Figures; sensitivity outputs are retained even if primary fits fail.
cols <- setNames(c('#D55E00','#009E73','#0072B2'),ages)
th <- theme_bw(base_size=12)+theme(panel.grid=element_blank(),legend.position='bottom',plot.title=element_text(face='bold'))
p1 <- predictions |> filter(spec=='Primary') |> ggplot(aes(week_date,fitted_pct,color=age_group))+geom_line(linewidth=.6)+facet_wrap(~pathogen,ncol=3)+scale_color_manual(values=cols)+labs(title='Joint age-specific segmented models',x='Week ending',y='Fitted positivity (%)',color='Age group')+th
ggsave(file.path(out,'08_01_AGE_FITTED.png'),p1,width=15,height=10,dpi=300)
p2 <- age_contrasts |> filter(spec=='Primary',window=='Cycle52',pathogen=='RSV') |> mutate(boundary=factor(boundary,levels=labels)) |> ggplot(aes(difference_pp,age_group,color=age_group))+geom_vline(xintercept=0,color='grey60')+geom_errorbar(aes(xmin=lower_pp,xmax=upper_pp),orientation='y',width=.12)+geom_point(aes(shape=uncertainty_status))+facet_wrap(~boundary)+scale_color_manual(values=cols,guide='none')+labs(title='RSV first-cycle modeled age-specific changes',x='Difference (percentage points)',y=NULL,caption='Nominal HAC intervals; extrapolated previous segment, not causal effects.')+th
ggsave(file.path(out,'08_02_RSV_AGE_CONTRASTS.png'),p2,width=13,height=5,dpi=300)
# Complete the display grid so unavailable contrasts are distinct from zero.
heat <- expand.grid(pathogen=pathogens,boundary=labels,
  pair=c(paste(ages[1],'vs',ages[2]),paste(ages[1],'vs',ages[3]),paste(ages[2],'vs',ages[3])),stringsAsFactors=FALSE) |>
  as_tibble() |> left_join(pairwise_contrasts |> filter(spec=='Primary',window=='Cycle52') |>
    mutate(pair=paste(age1,'vs',age2)) |> select(pathogen,boundary,pair,difference_pp,p_bh,wide_interval),
    by=c('pathogen','boundary','pair')) |>
  mutate(boundary=factor(boundary,levels=labels),
         tile_label=if_else(is.na(difference_pp),'NA',paste0(sprintf('%.1f',difference_pp),if_else(coalesce(p_bh<.05,FALSE),'*',''),if_else(coalesce(wide_interval,FALSE),'!',''))))
p3 <- ggplot(heat,aes(boundary,pathogen,fill=difference_pp))+geom_tile(color='white')+
  geom_text(aes(label=tile_label),size=3)+facet_wrap(~pair)+
  scale_fill_gradient2(low='#0072B2',mid='white',high='#D55E00',midpoint=0,na.value='grey80')+
  labs(title='Differences in modeled changes between age groups',x=NULL,y=NULL,fill='pp',
       caption='* BH-adjusted p < 0.05; ! interval exceeds possible range; grey/NA = unavailable. Exploratory, not causal.')+th
ggsave(file.path(out,'08_03_PAIRWISE_HEATMAP.png'),p3,width=15,height=7,dpi=300)
p4 <- residual_acf |> filter(spec=='Primary') |> ggplot(aes(lag,correlation,color=age_group))+geom_hline(yintercept=0,color='grey60')+geom_line()+facet_wrap(~pathogen,ncol=3)+scale_color_manual(values=cols)+labs(title='Calendar-aligned Pearson residual correlations',x='Lag (weeks)',y='Correlation',color='Age group')+th
ggsave(file.path(out,'08_04_RESIDUAL_ACF.png'),p4,width=14,height=9,dpi=300)
stopifnot(nrow(fit_log)==73L)
print(count(fit_log,glm_converged,hac_available,usable));print(filter(fit_log,!usable|message!=''),n=Inf)
print(filter(pp_interaction_tests,spec=='Primary',window=='Cycle52'),n=Inf)
print(filter(pairwise_contrasts,spec=='Primary',window=='Cycle52',pathogen=='RSV'),n=Inf,width=Inf)
# End. All contrasts ecological, exploratory, and conditional on model assumptions.

# 1. Model execution summary

fit_log |>
  count(glm_converged, hac_available, usable) |>
  print(n = Inf)


# 2. Remaining errors or warnings

fit_log |>
  filter(!usable | message != "") |>
  print(n = Inf, width = Inf)


# 3. SharedChanges model validation

fit_log |>
  filter(spec == "SharedChanges") |>
  print(n = Inf, width = Inf)


# 4. Unavailable primary contrasts

contrast_availability |>
  filter(
    spec == "Primary",
    status != "Estimable"
  ) |>
  print(n = Inf, width = Inf)


# 5. Primary global age interaction tests

pp_interaction_tests |>
  filter(
    spec == "Primary",
    window == "Cycle52"
  ) |>
  print(n = Inf, width = Inf)


# 6. Significant pairwise age comparisons

pairwise_contrasts |>
  filter(
    spec == "Primary",
    window == "Cycle52",
    p_bh < 0.05
  ) |>
  print(n = Inf, width = Inf)

