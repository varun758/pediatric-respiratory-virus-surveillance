# 09_NVSN_MULTIPATHOGEN_ANALYSIS.R | v1.1
# NVSN ARI: ecological temporal associations, NOT individual coinfection.
# Run from project root. No earlier scripts need to be rerun.
# Dependencies: dplyr, readr, ggplot2; splines and stats ship with R.
library(dplyr)
library(readr)
library(ggplot2)

# 01. Settings and frozen input verification -------------------------------
out <- 'output/multipathogen'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
fp <- read_csv('output/interrupted_time_series/00_INPUT_FINGERPRINT.csv', show_col_types=FALSE)
historical <- read_csv(input, show_col_types=FALSE)
stopifnot(nrow(fp)==1L, identical(as.character(fp$md5),unname(tools::md5sum(input))),
          nrow(historical)==47025L, !anyNA(historical$small_denominator),
          anyDuplicated(historical[c('week_date','pathogen','age_group')])==0L)
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
ages <- c('All','0-11 months','12-59 months','5-17 years')
eras <- c('Pre-pandemic','Disruption','Resurgence','Recent')
min_pairs <- 52L  # full-series correlations and lag scans
min_era_pairs <- 26L
lags <- -12:12
B <- 999L         # bootstrap replicates; increase to 4999 for final sensitivity
block_lengths <- c(8L, 13L, 26L)
primary_block <- 13L
set.seed(20261201)
write_csv(tibble(input=input, md5=unname(tools::md5sum(input))),file.path(out,'00_INPUT_FINGERPRINT.csv'))
write_csv(tibble(min_pairs=min_pairs,min_era_pairs=min_era_pairs,lag_min=min(lags),lag_max=max(lags),
                 bootstrap_replicates=B,primary_block=primary_block,block_lengths=paste(block_lengths,collapse=';')),
          file.path(out,'01_SETTINGS.csv'))

# 02. Preserve the entire weekly calendar; do not fill missing values -------
grid <- historical |> filter(age_group %in% ages) |>
  mutate(week_date=as.Date(week_date),
         era=factor(case_when(week_date<as.Date('2020-03-07')~eras[1],
                              week_date<as.Date('2021-07-03')~eras[2],
                              week_date<as.Date('2023-07-01')~eras[3],TRUE~eras[4]),levels=eras),
         raw=if_else(small_denominator,NA_real_,as.numeric(positivity)),
         include_flags=as.numeric(positivity)) |> arrange(age_group,pathogen,week_date)
calendar <- seq(min(grid$week_date),max(grid$week_date),by='7 days')
stopifnot(length(calendar)==475L,nrow(grid)==475L*9L*4L,
          sum(!is.na(grid$raw))==4144L+12251L,
          all(grid$week_date %in% calendar),setequal(grid$pathogen,pathogens),
          all(is.na(grid$raw)|between(grid$raw,0,100)),all(is.na(grid$include_flags)|between(grid$include_flags,0,100)))
grid <- grid |> mutate(time=as.numeric(week_date-min(calendar))/7,
                       year=as.integer(format(week_date,'%Y')),
                       phase=as.numeric(week_date-as.Date(paste0(year,'-01-01')))/
                         as.numeric(as.Date(paste0(year+1L,'-01-01'))-as.Date(paste0(year,'-01-01'))),
                       sin1=sin(2*pi*phase),cos1=cos(2*pi*phase),
                       sin2=sin(4*pi*phase),cos2=cos(4*pi*phase))
series_audit <- grid |> group_by(pathogen,age_group) |> summarise(calendar_weeks=n(),eligible=sum(!is.na(raw)),
                                                                  flagged=sum(small_denominator),missing=sum(is.na(include_flags)),.groups='drop')
write_csv(series_audit,file.path(out,'02_SERIES_AUDIT.csv'))

# 03. Remove shared trend and seasonality separately for each virus/age -----
# OLS on reported percentages is used ONLY as a descriptive residual filter.
# Fixed annual adjustment: two harmonics. Primary adjustment: natural spline
# (8 df) + era intercepts + era-specific harmonics. No model selection by p.
# SARS-CoV-2 has no pre-pandemic observations; drop unused era levels.
# Residuals may be negative; they are deviations, not predicted probabilities.
# AR1 innovations are a sensitivity (each series has its own filter), NOT
# classical transfer-function prewhitening. Never join across missing weeks.
residual_filter <- function(d, response, flexible=TRUE) {
  keep <- is.finite(d[[response]])
  z <- droplevels(d[keep,]); z$y <- z[[response]]
  f <- if(flexible) y ~ splines::ns(time,df=8) + era*(sin1+cos1+sin2+cos2) else y ~ sin1+cos1+sin2+cos2
  m <- lm(f,data=z)
  if(m$rank < length(coef(m))) stop('Rank-deficient adjustment model')
  ans <- rep(NA_real_,nrow(d)); ans[keep] <- residuals(m)
  list(residual=ans,rank=m$rank,rmse=sqrt(mean(residuals(m)^2)))
}
series_list <- list(); fit_log <- list()
for(a in ages) for(p in pathogens) {
  d <- grid |> filter(age_group==a,pathogen==p) |> arrange(week_date)
  stopifnot(identical(d$week_date,calendar))
  d$seasonal <- d$adjusted <- d$adjusted_flags <- rep(NA_real_,nrow(d))
  for(method in c('seasonal','adjusted','adjusted_flags')) {
    resp <- if(method=='adjusted_flags') 'include_flags' else 'raw'
    result <- tryCatch(residual_filter(d,resp,method!='seasonal'),error=function(e)e)
    ok <- !inherits(result,'error')
    if(ok) d[[method]] <- result$residual
    fit_log[[length(fit_log)+1L]] <- tibble(pathogen=p,age_group=a,method=method,usable=ok,
                                            rank=if(ok) result$rank else NA_integer_,rmse_pp=if(ok) result$rmse else NA_real_,
                                            message=if(ok) '' else conditionMessage(result))
  }
  previous <- c(NA_real_,head(d$adjusted,-1))
  valid <- is.finite(d$adjusted)&is.finite(previous)
  rho <- if(sum(valid)>=min_pairs && sum(previous[valid]^2)>0) sum(previous[valid]*d$adjusted[valid])/sum(previous[valid]^2) else NA_real_
  rho <- max(-.95,min(.95,rho))
  d$innovation <- d$adjusted-rho*previous
  d$first_difference <- d$raw-c(NA_real_,head(d$raw,-1))
  d$rho <- rho
  series_list[[paste(a,p,sep='|')]] <- d
}
fit_log <- bind_rows(fit_log)
series <- bind_rows(series_list)
write_csv(fit_log,file.path(out,'03_ADJUSTMENT_LOG.csv'))
write_csv(series |> select(week_date,pathogen,age_group,era,raw,seasonal,adjusted,adjusted_flags,innovation,first_difference,rho),file.path(out,'04_ADJUSTED_SERIES.csv'))
if(any(!fit_log$usable)) warning('Some adjustment models failed; associated results will be unavailable. See 03_ADJUSTMENT_LOG.csv')

# 04. Pairwise correlations on matched calendar dates ----------------------
safe_cor <- function(x,y,minimum=min_pairs,method='pearson') {
  ok <- is.finite(x)&is.finite(y); n <- sum(ok)
  r <- if(n>=minimum && sd(x[ok])>0 && sd(y[ok])>0) cor(x[ok],y[ok],method=method) else NA_real_
  c(n=n,r=r)
}
pairs <- combn(pathogens,2,simplify=FALSE)
methods <- c('raw','seasonal','adjusted','adjusted_flags','innovation','first_difference')
cor_rows <- list(); era_rows <- list(); lag_rows <- list(); boot_rows <- list()

# 05. Moving-block bootstrap helpers ---------------------------------------
# Resample paired CALENDAR rows in contiguous blocks, including missing cells.
# For lag scans, each row contains all 25 aligned lag pairs before resampling.
# This preserves local dependence and the dependence between lag estimates.
# Intervals/tests are approximate, conditional on the fitted residual filters.
# Centered bootstrap errors estimate the sampling distribution under zero;
# no iid cor.test p-values. Blocks cannot repair nonstationarity.
block_indices <- function(n,L,B) {
  replicate(B,head(as.vector(outer(0:(L-1L),sample.int(n-L+1L,ceiling(n/L),replace=TRUE),'+')),n))
}
# Columnwise correlation: efficient bootstrap across lag pairs.
col_cor <- function(X,Y,minimum=min_pairs) {
  valid <- is.finite(X)&is.finite(Y); X[!valid] <- 0; Y[!valid] <- 0
  n <- colSums(valid); sx <- colSums(X); sy <- colSums(Y)
  den <- sqrt(pmax(0,colSums(X^2)-sx^2/pmax(n,1))*pmax(0,colSums(Y^2)-sy^2/pmax(n,1)))
  r <- (colSums(X*Y)-sx*sy/pmax(n,1))/den
  r[n<minimum|!is.finite(r)] <- NA_real_
  pmax(-1,pmin(1,r))
}
# Generate a lagged vector without recycling or treating gaps as consecutive.
# Positive lag means virus A at week t compared with virus B at t+lag.
shift_future <- function(y,k) {
  n <- length(y); j <- seq_len(n)+k; ans <- rep(NA_real_,n)
  keep <- j>=1 & j<=n; ans[keep] <- y[j[keep]]; ans
}
indices <- lapply(block_lengths,function(L)block_indices(length(calendar),L,B))
names(indices) <- as.character(block_lengths)

# 06. Main pair loop: 36 pairs x 4 age classifications ----------------------
# All-age tests are the primary family; age-stratified tests form a separate
# exploratory family because All overlaps the three broad age groups.
# Lag inference is restricted to all ages; age lag scans are descriptive.
for(a in ages) for(pair in pairs) {
  p <- pair[1]; q <- pair[2]
  x <- series_list[[paste(a,p,sep='|')]]; y <- series_list[[paste(a,q,sep='|')]]
  for(method in methods) for(metric in c('pearson','spearman')) {
    z <- safe_cor(x[[method]],y[[method]],method=metric)
    cor_rows[[length(cor_rows)+1L]] <- tibble(age_group=a,virus_a=p,virus_b=q,method=method,metric=metric,n=as.integer(z['n']),r=unname(z['r']))
  }
  for(e in eras) for(method in c('raw','adjusted')) {
    ix <- x$era==e; z <- safe_cor(x[[method]][ix],y[[method]][ix],min_era_pairs)
    era_rows[[length(era_rows)+1L]] <- tibble(age_group=a,virus_a=p,virus_b=q,era=e,method=method,n=as.integer(z['n']),r=unname(z['r']))
  }
  for(method in c('raw','adjusted','innovation','first_difference')) {
    for(k in lags) {
      z <- safe_cor(x[[method]],shift_future(y[[method]],k))
      lag_rows[[length(lag_rows)+1L]] <- tibble(age_group=a,virus_a=p,virus_b=q,method=method,lag=k,n=as.integer(z['n']),r=unname(z['r']))
    }
  }
  # Primary adjusted zero-lag inference, with block-length sensitivity.
  # Restrict bootstrap support to the common calendar range of both series;
  # e.g. SARS-CoV-2 pre-availability is not resampled as observed history.
  both <- which(is.finite(x$adjusted)&is.finite(y$adjusted))
  r0 <- unname(safe_cor(x$adjusted,y$adjusted)['r'])
  if(is.finite(r0)) {
    span <- seq(min(both),max(both)); xx <- x$adjusted[span]; yy <- y$adjusted[span]
    for(L in block_lengths) {
      ix <- if(length(span)==length(calendar)) indices[[as.character(L)]] else block_indices(length(span),L,B)
      X <- matrix(xx[ix],nrow=nrow(ix)); Y <- matrix(yy[ix],nrow=nrow(ix))
      rr <- col_cor(X,Y); rr <- rr[is.finite(rr)]; nb <- length(rr)
      err <- rr-r0; good <- nb>=.9*B
      # Basic centered interval, intersected with correlation parameter space.
      ci <- if(good) r0-rev(quantile(err,c(.025,.975),names=FALSE)) else c(NA_real_,NA_real_)
      boot_rows[[length(boot_rows)+1L]] <- tibble(age_group=a,virus_a=p,virus_b=q,analysis='ZeroLag',block=L,
                                                  n=length(both),r=r0,lag=0L,valid_boot=nb,lower=max(-1,ci[1]),upper=min(1,ci[2]),
                                                  p_value=if(good) (1+sum(abs(err)>=abs(r0)))/(nb+1) else NA_real_)
    }
    # Overall lag scan: centered maximum absolute error over eligible lags.
    # Simultaneous band within a virus pair; omnibus p covers all scanned lags.
    if(a=='All') {
      Y <- sapply(lags,function(k)shift_future(y$adjusted,k)); X <- matrix(x$adjusted,nrow=length(calendar),ncol=length(lags))
      observed <- col_cor(X,Y); keep <- is.finite(observed)
      if(any(keep)) {
        X <- X[span,keep,drop=FALSE]; Y <- Y[span,keep,drop=FALSE]
        # Recompute observed correlations on the SAME bootstrap support.
        observed <- col_cor(X,Y); kl <- lags[keep]; keep2 <- is.finite(observed)
        X <- X[,keep2,drop=FALSE]; Y <- Y[,keep2,drop=FALSE]; kl <- kl[keep2]; observed <- observed[keep2]
        if(length(observed)) {
          for(L in block_lengths) {
            ix <- if(length(span)==length(calendar)) indices[[as.character(L)]] else block_indices(length(span),L,B)
            rr <- vapply(seq_len(B),function(b)col_cor(X[ix[,b],,drop=FALSE],Y[ix[,b],,drop=FALSE]),numeric(length(observed)))
            rr <- matrix(rr,nrow=length(observed)); ok <- colSums(is.finite(rr))==length(observed)
            nb <- sum(ok); good <- nb>=.9*B
            maxerr <- if(nb) apply(abs(rr[,ok,drop=FALSE]-observed),2,max) else numeric()
            critical <- if(good) unname(quantile(maxerr,.95)) else NA_real_
            peak <- which.max(abs(observed)); rpeak <- observed[peak]
            boot_rows[[length(boot_rows)+1L]] <- tibble(age_group=a,virus_a=p,virus_b=q,analysis='LagScan',block=L,
                                                        n=sum(is.finite(X[,peak])&is.finite(Y[,peak])),r=rpeak,lag=kl[peak],valid_boot=nb,
                                                        lower=max(-1,rpeak-critical),upper=min(1,rpeak+critical),
                                                        p_value=if(good) (1+sum(maxerr>=abs(rpeak)))/(nb+1) else NA_real_)
          }
        }
      }
    }
  }
}
correlations <- bind_rows(cor_rows)
era_correlations <- bind_rows(era_rows)
lag_correlations <- bind_rows(lag_rows)
bootstrap_results <- bind_rows(boot_rows) |> mutate(family=if_else(age_group=='All','Overall','Broad age groups')) |>
  group_by(analysis,block,family) |> mutate(p_bh=p.adjust(p_value,'BH')) |> ungroup()
# Best lag is descriptive; bootstrap LagScan uses common zero-lag support and
# may differ slightly from unrestricted full-calendar peak lag.
best_lags <- lag_correlations |> filter(is.finite(r)) |> group_by(age_group,virus_a,virus_b,method) |>
  arrange(desc(abs(r)),abs(lag),lag,.by_group=TRUE) |> slice_head(n=1) |> ungroup()
# Explicit availability and expected counts.
stopifnot(nrow(correlations)==144L*length(methods)*2L,nrow(lag_correlations)==144L*4L*25L)
write_csv(correlations,file.path(out,'05_CORRELATIONS.csv'))
write_csv(era_correlations,file.path(out,'06_ERA_CORRELATIONS.csv'))
write_csv(lag_correlations,file.path(out,'07_LAG_CORRELATIONS.csv'))
write_csv(best_lags,file.path(out,'08_BEST_LAGS_DESCRIPTIVE.csv'))
write_csv(bootstrap_results,file.path(out,'09_BOOTSTRAP_INFERENCE.csv'))
write_csv(correlations |> filter(!is.finite(r)),file.path(out,'10_UNAVAILABLE_CORRELATIONS.csv'))
write_csv(era_correlations |> filter(!is.finite(r)),file.path(out,'11_UNAVAILABLE_ERA_CORRELATIONS.csv'))

# 07. Clustering: use common complete weeks to obtain coherent distances -----
# All ages only; SARS-CoV-2 limits the common window. No missing-value imputation.
M <- sapply(pathogens,function(p)series_list[[paste('All',p,sep='|')]]$adjusted)
complete <- complete.cases(M)
cluster_audit <- tibble(common_weeks=sum(complete),first_week=if(any(complete))min(calendar[complete])else as.Date(NA_character_),
                        last_week=if(any(complete))max(calendar[complete])else as.Date(NA_character_))
write_csv(cluster_audit,file.path(out,'12_CLUSTER_COVERAGE.csv'))
if(sum(complete)>=min_pairs && all(apply(M[complete,,drop=FALSE],2,sd)>0)) {
  R <- cor(M[complete,,drop=FALSE])
  # Preserve matrix dimensions: pmax copies attributes from its first argument.
  distance_matrix <- sqrt(pmax(2 * (1 - R), 0))
  diag(distance_matrix) <- 0
  stopifnot(is.matrix(distance_matrix),
            all(dim(distance_matrix) == c(length(pathogens), length(pathogens))),
            all(is.finite(distance_matrix)),
            isSymmetric(distance_matrix))
  D <- as.dist(distance_matrix)
  stopifnot(attr(D, 'Size') == length(pathogens),
            length(D) == choose(length(pathogens), 2))
  hc <- hclust(D,method='average')
  write_csv(tibble(pathogen=names(cutree(hc,k=3)),cluster=cutree(hc,k=3)),file.path(out,'13_CLUSTER_MEMBERSHIP.csv'))
  png(file.path(out,'09_07_HIERARCHICAL_CLUSTERING.png'),width=2400,height=1600,res=300)
  plot(hc,main='Adjusted pathogen activity: hierarchical clustering',sub=paste('Common eligible weeks:',sum(complete)),xlab='',ylab='Correlation distance')
  dev.off()
} else warning('Clustering unavailable: insufficient complete weeks or constant series')

# 08. Figures --------------------------------------------------------------
base_theme <- theme_bw(base_size=12)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1),legend.position='bottom')
# Mirror same-week correlations for square matrices. No diagonal needed.
mirror <- function(d) bind_rows(d,d |> rename(tmp=virus_a) |> rename(virus_a=virus_b) |> rename(virus_b=tmp))
heat <- function(d,title,subtitle=NULL,facets=NULL) {
  p <- ggplot(mirror(d),aes(virus_a,virus_b,fill=r))+geom_tile(color='white')+
    geom_text(aes(label=ifelse(is.finite(r),sprintf('%.2f',r),'NA')),size=2.7)+
    scale_fill_gradient2(low='#0072B2',mid='white',high='#D55E00',limits=c(-1,1),na.value='grey80')+
    labs(title=title,subtitle=subtitle,x=NULL,y=NULL,fill='r')+base_theme+coord_equal()
  if(!is.null(facets)) p <- p+facet_wrap(facets)
  p
}
save_plot <- function(p,name,w=10,h=8) ggsave(file.path(out,name),p,width=w,height=h,dpi=300,bg='white')
allcor <- correlations |> filter(age_group=='All')
save_plot(heat(allcor |> filter(method=='raw',metric=='pearson'),'Raw weekly Pearson correlations','Pairwise matched eligible weeks; ecological associations'),'09_01_RAW_PEARSON.png')
save_plot(heat(allcor |> filter(method=='raw',metric=='spearman'),'Raw weekly Spearman correlations'),'09_02_RAW_SPEARMAN.png')
save_plot(heat(allcor |> filter(method=='adjusted',metric=='pearson'),'Trend- and season-adjusted correlations','Residual associations after era-specific seasonal adjustment'),'09_03_ADJUSTED_CORRELATIONS.png')
# Show all lags, not only a selected maximum; row orientation is explicit.
p <- lag_correlations |> filter(age_group=='All',method=='adjusted') |> mutate(pair=paste(virus_a,virus_b,sep=' / ')) |>
  ggplot(aes(lag,pair,fill=r))+geom_tile()+scale_fill_gradient2(low='#0072B2',mid='white',high='#D55E00',limits=c(-1,1),na.value='grey80')+
  labs(title='Adjusted pathogen lead–lag correlations',subtitle='Positive lag: first virus at t, second virus at t + lag',x='Lag (weeks)',y=NULL,fill='r')+base_theme
save_plot(p,'09_04_LEAD_LAG_HEATMAP.png',11,12)
save_plot(heat(era_correlations |> filter(age_group=='All',method=='adjusted'),'Adjusted correlations by epidemiological period','Descriptive; differing coverage and uncertainty',~era),'09_05_ERA_CORRELATIONS.png',15,13)
save_plot(heat(correlations |> filter(method=='adjusted',metric=='pearson'),'Adjusted correlations by age classification','All ages overlaps broad age categories; do not pool',~age_group),'09_06_AGE_CORRELATIONS.png',15,13)
p <- allcor |> filter(method %in% c('raw','adjusted'),metric=='pearson') |> mutate(pair=paste(virus_a,virus_b,sep=' / ')) |>
  ggplot(aes(r,pair,color=method))+geom_point(size=2)+geom_vline(xintercept=0,color='grey60')+
  scale_color_manual(values=c(raw='#999999',adjusted='#0072B2'))+labs(title='Raw versus adjusted pathogen associations',x='Pearson correlation',y=NULL,color=NULL)+base_theme
save_plot(p,'09_08_RAW_VS_ADJUSTED.png',10,12)

# 09. Final console checks and reproducibility ------------------------------
primary_zero <- bootstrap_results |> filter(analysis=='ZeroLag',block==primary_block,age_group=='All')
primary_lag <- bootstrap_results |> filter(analysis=='LagScan',block==primary_block)
print(fit_log |> count(method,usable),n=Inf)
print(primary_zero |> arrange(p_bh),n=Inf,width=Inf)
print(primary_lag |> arrange(p_bh),n=Inf,width=Inf)
print(cluster_audit)
writeLines(capture.output(sessionInfo()),file.path(out,'14_SESSION_INFO.txt'))
writeLines(c('All correlations are ecological, not patient-level coinfection or viral interference.',
             'Primary: adjusted all-age zero-lag Pearson; BH across estimable pairs.',
             'Broad-age zero-lag tests: separate BH family; not tests of differences between age groups.',
             'LagScan: all-age exploratory omnibus test and within-pair simultaneous basic band; BH across pairs.',
             'Block lengths 8, 13, 26 weeks; conditional on residual filters, no refitting; approximate under local stationarity.',
             'Era correlations and age-specific lag scans are descriptive only. No causal or forecasting claims.',
             'Missing values are never filled; lag scan bootstrap support is restricted to common zero-lag date range.',
             'Historical adjustment uses full series and MUST NOT be reused as a forecasting feature without refitting within training folds.'),file.path(out,'15_INTERPRETATION_NOTES.txt'))
cat('\nScript 09 complete. Outputs:',out,'\n')

#-===============================================

# 01. Confirm hierarchical clustering correction

dim(R)
dim(distance_matrix)
length(D)

print(cluster_audit)

print(cutree(hc, k = 3))


# 02. Adjustment model execution

fit_log |>
  count(method, usable) |>
  print(n = Inf)


# 03. Errors and warnings

fit_log |>
  filter(!usable | message != "") |>
  print(n = Inf, width = Inf)


# 04. Significant adjusted pathogen correlations

primary_zero |>
  filter(p_bh < 0.05) |>
  arrange(p_bh) |>
  print(n = Inf, width = Inf)


# 05. Significant lead-lag associations

primary_lag |>
  filter(p_bh < 0.05) |>
  arrange(p_bh) |>
  print(n = Inf, width = Inf)


# 06. RSV temporal relationships

primary_lag |>
  filter(virus_a == "RSV" | virus_b == "RSV") |>
  print(n = Inf, width = Inf)




