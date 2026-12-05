# 12_NVSN_MACHINE_LEARNING_FORECASTING.R | v1.0
# Learning project: compare direct multi-horizon ML with Script 11 benchmarks.
# Run from repository root. Do not re-run earlier scripts.
# Install once: install.packages(c('glmnet','ranger','xgboost'))
# All outcomes are weekly aggregate positivity percentages, not patient risk.
# Retrospective frozen-snapshot evaluation, NOT prospective real-time validation.

# 01. Packages, settings and reproducibility -------------------------------
required <- c('dplyr','readr','ggplot2','glmnet','ranger','xgboost')
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop('Install packages: ',paste(missing,collapse=', '))
library(dplyr)
library(readr)
library(ggplot2)
set.seed(2026)
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
benchmark_dir <- 'output/statistical_forecasting_v1_1'
out <- 'output/machine_learning'
dir.create(file.path(out,'checkpoints'),recursive=TRUE,showWarnings=FALSE)
horizons <- c(1L,2L,4L,8L)
models <- c('ElasticNet','RandomForest','XGBoost')
feature_sets <- c('Univariate','Multipathogen')
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
cutoff <- as.Date('2026-01-01')
min_train <- 104L
min_selection <- 12L
# Fixed modest complexity is deliberate: there are only hundreds of weeks.
# No tuning against 2026. These are fixed candidate models, not optimized ML.
# Elastic net: alpha=.5 mixes L1 (sparsity) and L2 (shrinkage).
# Lambda is selected on one chronological internal validation block.
# RF averages 150 randomized trees; larger leaves reduce overfitting.
# XGB adds shallow trees sequentially to reduce squared prediction error.
# Fixed RF and XGB settings avoid thousands of extra tuning fits.
settings <- list(alpha=.5,lambda_grid=10^seq(1,-2,length.out=15),
                 trees=150L,min_node=8L,depth=2L,rounds=80L,eta=.05,
                 min_train=min_train,min_selection=min_selection,seed=2026L)
fp <- read_csv(file.path(benchmark_dir,'00_INPUT_FINGERPRINT.csv'),show_col_types=FALSE)
md5 <- unname(tools::md5sum(input))
stopifnot(length(md5)==1L,!is.na(md5),nrow(fp)==1L,identical(as.character(fp$md5),md5))
benchmark_file <- file.path(benchmark_dir,'04_ALL_FORECASTS.csv')
benchmark <- read_csv(benchmark_file,show_col_types=FALSE) |> filter(age_group=='All')
keys <- c('pathogen','age_group','origin','target_date','horizon','mode','split')
# Read exact origin/target combinations from Script 11 rather than guessing dates.
plan <- benchmark |> distinct(across(all_of(keys)),observed) |> arrange(pathogen,origin,horizon)
stopifnot(anyDuplicated(plan[keys])==0L,all(plan$horizon %in% horizons),
          setequal(plan$pathogen,pathogens),all(plan$target_date==plan$origin+7*plan$horizon))
write_csv(tibble(input=input,md5=md5,benchmark_md5=unname(tools::md5sum(benchmark_file))),file.path(out,'00_INPUT_FINGERPRINT.csv'))
writeLines(capture.output(dput(settings)),file.path(out,'01_SETTINGS.txt'))

# 02. Construct calendar-aligned predictors -------------------------------
raw <- read_csv(input,show_col_types=FALSE) |> filter(age_group=='All')
calendar <- seq(min(raw$week_date),max(raw$week_date),by='7 days')
stopifnot(anyDuplicated(raw[c('pathogen','week_date')])==0L, !anyNA(raw$small_denominator))
Y <- matrix(NA_real_,length(calendar),length(pathogens),dimnames=list(NULL,pathogens))
for(p in pathogens){
  d <- raw |> filter(pathogen==p)
  Y[match(d$week_date,calendar),p] <- ifelse(d$small_denominator,NA_real_,d$positivity)
}
stopifnot(all(is.na(Y) | (Y>=0 & Y<=100)))
# A row dated t is a forecast ORIGIN, not the target date.
# lag0 is the latest known observation at t; lag1 is t-1 week.
# Calendar gaps remain NA. No backwards filling or centered rolling averages.
lag_vec <- function(y,k) if(k==0L) y else c(rep(NA_real_,k),head(y,-k))
roll <- function(y,k,fun){
  vapply(seq_along(y),function(i){
    if(i<k) return(NA_real_)
    z <- y[seq.int(i-k+1L,i)]
    if(any(!is.finite(z))) return(NA_real_)
    fun(z)
  },numeric(1))
}
year <- as.integer(format(calendar,'%Y'))
phase <- as.numeric(calendar-as.Date(paste0(year,'-01-01')))/as.numeric(as.Date(paste0(year+1L,'-01-01'))-as.Date(paste0(year,'-01-01')))
calendar_x <- data.frame(sin1=sin(2*pi*phase),cos1=cos(2*pi*phase),sin2=sin(4*pi*phase),cos2=cos(4*pi*phase))
make_features <- function(p,feature_set){
  y <- Y[,p]
  x <- calendar_x
  for(k in c(0,1,2,3,4,8,12,52)) x[[paste0('own_lag',k)]] <- lag_vec(y,k)
  for(k in c(4,8,12)){
    x[[paste0('own_mean',k)]] <- roll(y,k,mean)
    x[[paste0('own_sd',k)]] <- roll(y,k,sd)
  }
  x$own_change1 <- y-lag_vec(y,1)
  x$own_change4 <- y-lag_vec(y,4)
  if(feature_set=='Multipathogen'){
    # Fixed lags across all other viruses; do not reuse full-history correlations
    # or selected lead-lag features from Script 09 (would leak future knowledge).
    for(q in setdiff(pathogens,p)) for(k in c(0,1,4,8))
      x[[paste0(make.names(q),'_lag',k)]] <- lag_vec(Y[,q],k)
  }
  x
}

# 03. Training-only preprocessing ----------------------------------------
# Median imputation is fit exclusively on training rows. Missingness indicators
# preserve information about unavailable features; no outcome is ever imputed.
# All-missing and constant training columns are dropped. The same columns and
# medians are applied to validation/test rows. glmnet standardizes internally.
prepare_x <- function(train,test){
  train <- as.data.frame(train); test <- as.data.frame(test)
  keep <- names(train)[vapply(train,function(z) any(is.finite(z)),logical(1))]
  train <- train[keep]; test <- test[keep]
  for(nm in keep){
    m <- median(train[[nm]][is.finite(train[[nm]])])
    train[[paste0(nm,'_missing')]] <- as.integer(!is.finite(train[[nm]]))
    test[[paste0(nm,'_missing')]] <- as.integer(!is.finite(test[[nm]]))
    train[[nm]][!is.finite(train[[nm]])] <- m
    test[[nm]][!is.finite(test[[nm]])] <- m
  }
  varying <- names(train)[vapply(train,function(z) length(unique(z))>1L,logical(1))]
  if(length(varying)<2L) stop('Too few varying predictors')
  list(train=as.matrix(train[varying]),test=as.matrix(test[varying]))
}
clip <- function(x) pmin(100,pmax(0,as.numeric(x)))

# 04. Fit one direct-horizon model ----------------------------------------
# Direct forecasting fits a separate response y[t+h] for each horizon h.
# Unlike recursive prediction it does not feed forecasts back as observations.
# Inner validation: last 20% of labelled rows (at least 16). Purge training
# labels that would not be known at the FIRST inner validation origin.
fit_ml <- function(model,x,y,idx,test,h){
  xx <- prepare_x(x[idx,,drop=FALSE],test)
  chosen <- NA_real_
  if(model=='ElasticNet'){
    nv <- max(16L,floor(.20*length(idx)))
    val <- tail(idx,nv)
    tr <- idx[idx+h<=min(val)]
    if(length(tr)<52L) stop('Insufficient purged inner training rows')
    inner <- prepare_x(x[tr,,drop=FALSE],x[val,,drop=FALSE])
    f <- glmnet::glmnet(inner$train,y[tr+h],alpha=settings$alpha,lambda=settings$lambda_grid)
    pv <- predict(f,inner$test,s=settings$lambda_grid)
    err <- colMeans(abs(sweep(pv,1,y[val+h],'-')))
    chosen <- settings$lambda_grid[which.min(err)]
    # Refit using all eligible labelled rows after selecting lambda.
    f <- glmnet::glmnet(xx$train,y[idx+h],alpha=settings$alpha,lambda=settings$lambda_grid)
    pred <- predict(f,xx$test,s=chosen)
  } else if(model=='RandomForest'){
    # Bagging + random feature subsets reduce correlation between trees.
    f <- ranger::ranger(x=as.data.frame(xx$train),y=y[idx+h],
      num.trees=settings$trees,min.node.size=settings$min_node,
      mtry=max(1L,floor(sqrt(ncol(xx$train)))),num.threads=1L,seed=settings$seed)
    pred <- predict(f,data=as.data.frame(xx$test))$predictions
  } else if(model=='XGBoost'){
    # Shallow trees + learning rate control boosting complexity.
    f <- xgboost::xgb.train(params=list(objective='reg:squarederror',
      max_depth=settings$depth,eta=settings$eta,subsample=.8,colsample_bytree=.8,
      min_child_weight=5,lambda=1,nthread=1,seed=settings$seed),
      data=xgboost::xgb.DMatrix(xx$train,label=y[idx+h]),nrounds=settings$rounds,verbose=0)
    pred <- predict(f,xgboost::xgb.DMatrix(xx$test))
  } else stop('Unknown model')
  stopifnot(length(pred)==1L,is.finite(pred))
  list(prediction=clip(pred),lambda=chosen,n_features=ncol(xx$train))
}

# 05. Rolling origin loop and resumable checkpoints ------------------------
# Train labels MUST be observed by the current origin: t+h <= origin.
# This is essential for direct multi-horizon ML; splitting only by feature
# dates would leak future target values near each training boundary.
# Require current target positivity to match Script 11 eligibility.
# Exclude rows before the target pathogen was observed (e.g. SARS-CoV-2).
# Earlier missing predictors for other pathogens may be imputed from training.
script_version <- '12_v1.0'
cache_key <- list(version=script_version,md5=md5,benchmark=unname(tools::md5sum(benchmark_file)),
                  settings=settings,packages=vapply(required,function(p) as.character(packageVersion(p)),character(1)),R=R.version.string)
results <- list()
for(p in pathogens){
  checkpoint <- file.path(out,'checkpoints',paste0(make.names(p),'.rds'))
  old <- if(file.exists(checkpoint)) tryCatch(readRDS(checkpoint),error=function(e) NULL) else NULL
  if(!is.null(old)&&identical(old$key,cache_key)){
    results[[p]] <- old$data; message('Resumed ',p); next
  }
  d <- plan |> filter(pathogen==p)
  y <- Y[,p]
  xs <- lapply(feature_sets,function(s) make_features(p,s)); names(xs) <- feature_sets
  rows <- list()
  for(j in seq_len(nrow(d))){
    if(j%%20L==1L) message(p,' | target ',j,'/',nrow(d))
    i <- match(d$origin[j],calendar); h <- d$horizon[j]
    stopifnot(!is.na(i),i>h)
    # Align observed target with frozen benchmark (including missingness).
    actual <- if(i+h<=length(y)) y[i+h] else NA_real_
    stopifnot(isTRUE(all.equal(actual,d$observed[j],tolerance=1e-8)))
    idx <- seq_len(i-h)
    idx <- idx[is.finite(y[idx]) & is.finite(y[idx+h])]
    for(s in feature_sets) for(m in models){
      warnings <- character()
      ans <- tryCatch(withCallingHandlers({
        if(length(idx)<min_train) stop('Insufficient labelled training rows')
        stopifnot(max(idx+h)<=i)
        fit_ml(m,xs[[s]],y,idx,xs[[s]][i,,drop=FALSE],h)
      },warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
      ok <- !inherits(ans,'error')
      rows[[length(rows)+1L]] <- d[j,] |> mutate(model=m,feature_set=s,
        model_id=paste(m,s,sep='_'),usable=ok,train_n=length(idx),
        last_training_target=if(length(idx)) calendar[max(idx+h)] else as.Date(NA_character_),
        prediction=if(ok) ans$prediction else NA_real_,lambda=if(ok) ans$lambda else NA_real_,
        n_features=if(ok) ans$n_features else NA_integer_,
        message=if(ok) paste(unique(warnings),collapse='; ') else conditionMessage(ans))
    }
  }
  results[[p]] <- bind_rows(rows)
  tmp <- paste0(checkpoint,'.tmp'); saveRDS(list(key=cache_key,data=results[[p]]),tmp)
  if(!file.rename(tmp,checkpoint)) stop('Checkpoint rename failed: ',checkpoint)
  message('Finished ',p)
}
forecasts <- bind_rows(results)
stopifnot(nrow(forecasts)==nrow(plan)*length(models)*length(feature_sets),
          anyDuplicated(forecasts[c(keys,'model_id')])==0L,
          all(is.na(forecasts$last_training_target)|forecasts$last_training_target<=forecasts$origin))
fit_log <- forecasts |> select(all_of(keys),model,feature_set,usable,train_n,n_features,lambda,message)
write_csv(fit_log,file.path(out,'02_FIT_LOG.csv'))
write_csv(forecasts,file.path(out,'03_ALL_FORECASTS.csv'))

# 06. Fair comparison and selection ---------------------------------------
# Freeze selections using development targets strictly before Jan 1 2026.
# A retrospective test forecast must ALSO originate on/after Jan 1 2026;
# otherwise model selection could use observations not yet available then.
# Retain excluded boundary forecasts in raw output, not in selection scoring.
ml <- forecasts |> select(all_of(keys),observed,model_id,prediction)
stat <- benchmark |> transmute(across(all_of(keys)),observed,model_id=model,prediction)
combined <- bind_rows(stat,ml)
backtest <- combined |> filter(mode=='Backtest',is.finite(observed),
  split=='Development' | (split=='Retrospective2026' & origin>=cutoff))
stopifnot(anyDuplicated(backtest[c(keys,'model_id')])==0L)
all_ids <- c(unique(stat$model_id),unique(ml$model_id))
coverage <- backtest |> group_by(pathogen,horizon,split,model_id) |>
  summarise(n_targets=n(),n_predictions=sum(is.finite(prediction)),coverage=n_predictions/n_targets,.groups='drop')
common_keys <- backtest |> group_by(across(all_of(keys))) |>
  summarise(n_models=sum(is.finite(prediction)),.groups='drop') |> filter(n_models==length(all_ids)) |> select(all_of(keys))
common <- semi_join(backtest,common_keys,by=keys)
score <- function(d) d |> filter(is.finite(prediction)) |>
  group_by(pathogen,age_group,horizon,split,model_id) |>
  summarise(n=n(),mae_pp=mean(abs(prediction-observed)),rmse_pp=sqrt(mean((prediction-observed)^2)),
    bias_pp=mean(prediction-observed),.groups='drop')
metrics_common <- score(common)
metrics_available <- score(backtest)
# Compare matched univariate vs multipathogen predictions for the SAME algorithm.
# Positive skill means additional pathogen inputs reduced MAE; not causal proof.
pair <- forecasts |> filter(mode=='Backtest',is.finite(observed),is.finite(prediction),
  split=='Development' | (split=='Retrospective2026' & origin>=cutoff))
u <- pair |> filter(feature_set=='Univariate') |> select(all_of(keys),model,observed,uni=prediction)
m <- pair |> filter(feature_set=='Multipathogen') |> select(all_of(keys),model,multi=prediction)
incremental <- inner_join(u,m,by=c(keys,'model')) |> group_by(pathogen,horizon,split,model) |>
  summarise(n=n(),mae_uni=mean(abs(uni-observed)),mae_multi=mean(abs(multi-observed)),
    improvement_pp=mae_uni-mae_multi,skill=if(mae_uni>0) 1-mae_multi/mae_uni else NA_real_,.groups='drop')
# Select ML only from development common support. Keep statistical comparison
# separately; Script 13 will compare development-selected models across families.
selection <- metrics_common |> filter(split=='Development',model_id %in% unique(ml$model_id),n>=min_selection) |>
  arrange(pathogen,horizon,mae_pp,model_id) |> group_by(pathogen,age_group,horizon) |> slice_head(n=1) |> ungroup() |>
  transmute(pathogen,age_group,horizon,model_id,development_n=n,development_mae=mae_pp)
selected_test <- selection |> left_join(metrics_common |> filter(split=='Retrospective2026') |> select(-split),by=c('pathogen','age_group','horizon','model_id'))
future_selected <- forecasts |> filter(mode=='SnapshotFuture') |> inner_join(selection,by=c('pathogen','age_group','horizon','model_id'))
write_csv(coverage,file.path(out,'04_EVALUATION_COVERAGE.csv'))
write_csv(metrics_common,file.path(out,'05_METRICS_COMMON_SUPPORT.csv'))
write_csv(metrics_available,file.path(out,'06_METRICS_AVAILABLE_CASE.csv'))
write_csv(incremental,file.path(out,'07_INCREMENTAL_MULTIPATHOGEN_SKILL.csv'))
write_csv(selection,file.path(out,'08_DEVELOPMENT_SELECTION.csv'))
write_csv(selected_test,file.path(out,'09_SELECTED_RETROSPECTIVE2026.csv'))
write_csv(forecasts |> filter(mode=='SnapshotFuture'),file.path(out,'10_SNAPSHOT_ALL_MODELS.csv'))
write_csv(future_selected,file.path(out,'11_SNAPSHOT_SELECTED_MODELS.csv'))
write_csv(common_keys,file.path(out,'12_COMMON_TARGET_KEYS.csv'))

# 07. Figures: descriptive performance, not statistical superiority tests ---
if(nrow(metrics_common)){
  g <- metrics_common |> filter(split=='Retrospective2026') |>
    ggplot(aes(model_id,pathogen,fill=mae_pp))+geom_tile(color='white')+
    geom_text(aes(label=round(mae_pp,2)),size=3)+facet_wrap(~horizon)+
    scale_fill_gradient(low='white',high='#D55E00')+theme_minimal()+
    theme(axis.text.x=element_text(angle=55,hjust=1),panel.grid=element_blank())+
    labs(title='Retrospective forecasting: common target weeks',x=NULL,y=NULL,fill='MAE (pp)')
  ggsave(file.path(out,'12_01_MODEL_MAE.png'),g,width=15,height=9,dpi=300)
}
if(nrow(incremental)){
  g <- incremental |> filter(split=='Retrospective2026') |>
    ggplot(aes(factor(horizon),pathogen,fill=improvement_pp))+geom_tile(color='white')+
    geom_text(aes(label=round(improvement_pp,2)),size=3)+facet_wrap(~model)+
    scale_fill_gradient2(low='#D55E00',mid='white',high='#0072B2',midpoint=0)+theme_minimal()+
    theme(panel.grid=element_blank())+labs(title='Incremental value of other pathogen inputs',x='Horizon (weeks)',y=NULL,fill='MAE reduction (pp)')
  ggsave(file.path(out,'12_02_MULTIPATHOGEN_SKILL.png'),g,width=13,height=7,dpi=300)
}
if(nrow(selected_test)){
  g <- selected_test |> ggplot(aes(factor(horizon),mae_pp,color=pathogen,group=pathogen))+
    geom_line()+geom_point()+theme_minimal()+labs(title='Development-selected ML models: retrospective errors',x='Horizon (weeks)',y='MAE (pp)')
  ggsave(file.path(out,'12_03_SELECTED_ML.png'),g,width=10,height=6,dpi=300)
}
writeLines(c('Direct horizon models; training labels available at each origin.',
 'Elastic Net uses one purged chronological validation block; RF and XGB fixed settings.',
 'Retrospective evaluation excludes origins before 2026-01-01 even if target is in 2026.',
 'No prediction intervals for ML in this version. No formal superiority claims.',
 'Same-origin other-pathogen inputs assume simultaneous data availability; reporting delays not modeled.',
 'Missing features use training medians and indicators; no outcome imputation.',
 'Common support may exclude difficult targets; consult coverage and available-case results.',
 'Frozen snapshot has already been explored; this is not independent prospective validation.',
 'Do not interpret multipathogen predictive value as biological interaction.'),file.path(out,'13_INTERPRETATION_NOTES.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'14_SESSION_INFO.txt'))
print(fit_log |> count(model,feature_set,usable),n=Inf)
print(selection,n=Inf)
message('Script 12 complete. Review ',out)

#-==============

# 01. Model execution summary

fit_log |>
  count(model, feature_set, usable) |>
  print(n = Inf)


# 02. Errors and warnings

fit_log |>
  filter(!usable | message != "") |>
  count(model, feature_set, message, sort = TRUE) |>
  print(n = Inf, width = Inf)


# 03. Selected machine learning models

selection |>
  print(n = Inf, width = Inf)


# 04. RSV comparison across all 11 forecasting approaches

metrics_common |>
  filter(
    pathogen == "RSV",
    split == "Retrospective2026"
  ) |>
  arrange(horizon, mae_pp) |>
  print(n = Inf, width = Inf)


# 05. Incremental value of multipathogen features

incremental |>
  filter(split == "Retrospective2026") |>
  group_by(model, horizon) |>
  summarise(
    improved = sum(improvement_pp > 0),
    total = n(),
    mean_skill = mean(skill, na.rm = TRUE),
    .groups = "drop"
  ) |>
  print(n = Inf)


# 06. Selected ML model performance

print(selected_test, n = Inf, width = Inf)








