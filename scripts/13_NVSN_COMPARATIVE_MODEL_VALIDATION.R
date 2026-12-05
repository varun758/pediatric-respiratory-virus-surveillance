# ======================================================================
# 13 - NVSN COMPARATIVE MODEL VALIDATION | v1.0
# Personal public-data learning project. Run from repository root.
# NO model fitting: reuse the frozen predictions from Scripts 11 V1.1/12.
# ======================================================================
library(dplyr)
library(readr)
library(ggplot2)

# 01. Settings and provenance -------------------------------------------
# A forecast is a (pathogen, age, origin, target, horizon) combination.
# We compare algorithms on precisely the same outcomes, not just the same year.
input <- 'data/processed/NVSN_HISTORICAL_COMPLETE.csv'
stat_dir <- 'output/statistical_forecasting_v1_1'
ml_dir <- 'output/machine_learning'
out <- 'output/comparative_validation'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
stat_file <- file.path(stat_dir,'04_ALL_FORECASTS.csv')
ml_file <- file.path(ml_dir,'03_ALL_FORECASTS.csv')
stat_fp <- file.path(stat_dir,'00_INPUT_FINGERPRINT.csv')
ml_fp <- file.path(ml_dir,'00_INPUT_FINGERPRINT.csv')
stopifnot(all(file.exists(c(input,stat_file,ml_file,stat_fp,ml_fp))))
md5 <- function(path) unname(tools::md5sum(path))
sf <- read_csv(stat_fp,show_col_types=FALSE)
mf <- read_csv(ml_fp,show_col_types=FALSE)
stopifnot(nrow(sf)==1L,nrow(mf)==1L,sf$md5==md5(input),mf$md5==md5(input),
          mf$benchmark_md5==md5(stat_file))
write_csv(tibble(input=input,md5=md5(input),benchmark_md5=md5(stat_file),
                 ml_md5=md5(ml_file)),file.path(out,'00_INPUT_FINGERPRINT.csv'))
cutoff <- as.Date('2026-01-01')
min_dev <- 12L
horizons <- c(1,2,4,8)
pathogens <- c('Adenovirus','EV-D68','HCOV','HMPV','Influenza','PIV','RSV','RV/EV','SARS-CoV-2')
stat_ids <- c('Naive','SeasonalNaive','ETS','ARIMA','GAM')
ml_ids <- c('ElasticNet_Univariate','ElasticNet_Multipathogen','RandomForest_Univariate',
            'RandomForest_Multipathogen','XGBoost_Univariate','XGBoost_Multipathogen')
ids <- c(stat_ids,ml_ids)
keys <- c('pathogen','age_group','origin','target_date','horizon','mode','split')
series_keys <- c('pathogen','age_group','horizon')
writeLines(c('Development targets before 2026-01-01; retrospective origins >= 2026-01-01.',
             paste('Minimum development targets:',min_dev),'All-age series only; 11 approaches.',
             'Tie rule: lowest MAE, then alphabetical model ID. No retrospective winner selection.'),
           file.path(out,'01_SETTINGS.txt'))

# 02. Input validation --------------------------------------------------
s <- read_csv(stat_file,show_col_types=FALSE) |> filter(age_group=='All')
m <- read_csv(ml_file,show_col_types=FALSE) |> filter(age_group=='All')
stopifnot(setequal(s$model,stat_ids),setequal(m$model_id,ml_ids),
          setequal(s$pathogen,pathogens),setequal(m$pathogen,pathogens),
          all(s$horizon %in% horizons),all(m$horizon %in% horizons),
          all(s$target_date==s$origin+7*s$horizon),all(m$target_date==m$origin+7*m$horizon),
          anyDuplicated(s[c(keys,'model')])==0L,anyDuplicated(m[c(keys,'model_id')])==0L,
          all(is.na(m$last_training_target)|m$last_training_target<=m$origin))
# Check that the target labels and dates agree across models and files.
sp <- s |> distinct(across(all_of(keys)),observed)
mp <- m |> distinct(across(all_of(keys)),observed)
stopifnot(anyDuplicated(sp[keys])==0L,anyDuplicated(mp[keys])==0L,
          nrow(anti_join(sp,mp,by=keys))==0L,nrow(anti_join(mp,sp,by=keys))==0L)
check <- inner_join(sp,mp,by=keys,suffix=c('.stat','.ml'))
stopifnot(all(is.na(check$observed.stat)==is.na(check$observed.ml)),
          all(abs(check$observed.stat-check$observed.ml)<1e-8,na.rm=TRUE))
stat <- s |> transmute(across(all_of(keys)),observed,model_id=model,family='Statistical',
                     prediction,lower80,upper80,lower95,upper95)
ml <- m |> transmute(across(all_of(keys)),observed,model_id,family='ML',prediction,
                    lower80=NA_real_,upper80=NA_real_,lower95=NA_real_,upper95=NA_real_)
combined <- bind_rows(stat,ml)
stopifnot(anyDuplicated(combined[c(keys,'model_id')])==0L,
          all(is.na(combined$prediction)|(is.finite(combined$prediction)&combined$prediction>=0&combined$prediction<=100)),
          all(is.na(combined$observed)|(is.finite(combined$observed)&combined$observed>=0&combined$observed<=100)))
# Important: a 2026 target forecast from December 2025 cannot be evaluated
# as a prediction from a model selection rule that used all 2025 outcomes.
# Retain excluded rows in an audit instead of silently dropping them.
audit <- combined |> mutate(status=case_when(
  mode!='Backtest' ~ 'Not retrospective backtest',
  target_date>=cutoff & origin<cutoff ~ 'Before selection cutoff',
  !is.finite(observed) ~ 'Missing outcome',
  target_date<cutoff & split=='Development' ~ 'Eligible',
  origin>=cutoff & split=='Retrospective2026' ~ 'Eligible',
  TRUE ~ 'Outside evaluation'))
write_csv(audit |> count(pathogen,horizon,split,status),file.path(out,'02_EXCLUSION_AUDIT.csv'))
backtest <- audit |> filter(status=='Eligible')
# Common support requires all 11 predictions at the same origin and target.
# Available-case metrics are secondary because missingness can change difficulty.
common_keys <- backtest |> group_by(across(all_of(keys))) |>
  summarise(n_models=n_distinct(model_id[is.finite(prediction)]),.groups='drop') |>
  filter(n_models==length(ids)) |> select(all_of(keys))
common <- semi_join(backtest,common_keys,by=keys)
stopifnot(nrow(common)>0)
coverage <- backtest |> group_by(pathogen,horizon,split,model_id) |>
  summarise(n_eligible=n(),n_prediction=sum(is.finite(prediction)),.groups='drop') |>
  mutate(coverage=n_prediction/n_eligible)
write_csv(coverage,file.path(out,'03_COVERAGE.csv'))
write_csv(common_keys,file.path(out,'04_COMMON_TARGET_KEYS.csv'))

# 03. Score predictions -------------------------------------------------
# MAE is mean |prediction - actual| (percentage points, NOT percent error).
# RMSE penalizes large misses more strongly. Bias > 0 = overprediction.
score <- function(d){
  d |> filter(is.finite(prediction)) |>
    group_by(pathogen,age_group,horizon,split,model_id,family) |>
    summarise(n=n(),mae_pp=mean(abs(prediction-observed)),
              rmse_pp=sqrt(mean((prediction-observed)^2)),
              bias_pp=mean(prediction-observed),.groups='drop')
}
metrics_common <- score(common)
metrics_available <- score(backtest)
write_csv(metrics_common,file.path(out,'05_METRICS_COMMON.csv'))
write_csv(metrics_available,file.path(out,'06_METRICS_AVAILABLE.csv'))
# Relative skill = 1 - model MAE / benchmark MAE, on the same targets.
# Positive skill is better; undefined if the benchmark error is zero.
base_scores <- metrics_common |> filter(model_id %in% c('Naive','SeasonalNaive')) |>
  transmute(across(all_of(series_keys)),split,benchmark=model_id,benchmark_mae=mae_pp)
skill <- inner_join(metrics_common,base_scores,by=c(series_keys,'split'),relationship='many-to-many') |>
  mutate(skill=if_else(benchmark_mae>0,1-mae_pp/benchmark_mae,NA_real_))
write_csv(skill,file.path(out,'07_BENCHMARK_SKILL.csv'))

# 04. Lock model selections using development ONLY ----------------------
# Choose a statistical winner, an ML winner, and an overall winner for each
# pathogen/horizon. The retrospective data are NOT used to pick any winner.
dev <- metrics_common |> filter(split=='Development',n>=min_dev)
family_selection <- dev |> arrange(mae_pp,model_id) |>
  group_by(across(all_of(series_keys)),family) |> slice_head(n=1) |> ungroup() |>
  transmute(across(all_of(series_keys)),selection_type=family,model_id,
            development_n=n,development_mae=mae_pp)
overall_selection <- dev |> arrange(mae_pp,model_id) |>
  group_by(across(all_of(series_keys))) |> slice_head(n=1) |> ungroup() |>
  transmute(across(all_of(series_keys)),selection_type='Overall',model_id,
            development_n=n,development_mae=mae_pp)
selection <- bind_rows(family_selection,overall_selection)
# Explicitly show whether each expected series has all three choices.
expected <- expand.grid(pathogen=pathogens,age_group='All',horizon=horizons,
                        selection_type=c('Statistical','ML','Overall'),stringsAsFactors=FALSE)
selection_audit <- left_join(as_tibble(expected),selection,by=c(series_keys,'selection_type')) |>
  mutate(status=if_else(is.na(model_id),'Insufficient common development targets','Selected'))
write_csv(selection_audit,file.path(out,'08_SELECTION_AUDIT.csv'))
write_csv(selection,file.path(out,'09_LOCKED_SELECTION.csv'))
test <- metrics_common |> filter(split=='Retrospective2026') |> select(-split)
selected_test <- left_join(selection,test,by=c(series_keys,'model_id'))
write_csv(selected_test,file.path(out,'10_SELECTED_RETROSPECTIVE2026.csv'))
# A leaderboard on retrospective data describes observed performance only.
# Never use this leaderboard to replace the locked model choices.
rankings <- metrics_common |> group_by(across(all_of(series_keys)),split) |>
  mutate(rank_mae=min_rank(mae_pp)) |> ungroup() |> arrange(pathogen,horizon,split,rank_mae)
write_csv(rankings,file.path(out,'11_DESCRIPTIVE_RANKINGS.csv'))

# 05. Matched comparison of locked statistical and ML strategies ---------
# Compare errors at the individual origin/target level. This avoids comparing
# aggregate MAEs from different subsets. Positive improvement favors ML.
selected_rows <- common |> filter(split=='Retrospective2026') |>
  inner_join(selection |> filter(selection_type %in% c('Statistical','ML')),
             by=c(series_keys,'model_id'),relationship='many-to-one')
a <- selected_rows |> filter(selection_type=='Statistical') |>
  transmute(across(all_of(keys)),observed,stat_model=model_id,stat_pred=prediction)
b <- selected_rows |> filter(selection_type=='ML') |>
  transmute(across(all_of(keys)),ml_model=model_id,ml_pred=prediction)
paired_errors <- inner_join(a,b,by=keys) |>
  mutate(stat_error=abs(stat_pred-observed),ml_error=abs(ml_pred-observed),
         improvement_pp=stat_error-ml_error)
paired_summary <- paired_errors |> group_by(across(all_of(series_keys)),stat_model,ml_model) |>
  summarise(n=n(),stat_mae=mean(stat_error),ml_mae=mean(ml_error),
            improvement_pp=mean(improvement_pp),ml_wins=sum(improvement_pp>0),
            ties=sum(improvement_pp==0),.groups='drop') |>
  mutate(skill=if_else(stat_mae>0,1-ml_mae/stat_mae,NA_real_))
write_csv(paired_errors,file.path(out,'12_PAIRED_ERRORS.csv'))
write_csv(paired_summary,file.path(out,'13_PAIRED_STRATEGY_COMPARISON.csv'))
# No t-test or Diebold-Mariano p-value here: 10-11 targets and overlapping
# multi-week forecasts offer limited independent information.
# Summarize across pathogens with equal weight, not as independent samples.
horizon_summary <- paired_summary |> group_by(horizon) |>
  summarise(n_pathogens=n(),ml_improved=sum(improvement_pp>0),
            mean_improvement_pp=mean(improvement_pp),mean_skill=if(all(is.na(skill))) NA_real_ else mean(skill,na.rm=TRUE),.groups='drop')
write_csv(horizon_summary,file.path(out,'14_HORIZON_SUMMARY.csv'))

# 06. Incremental multipathogen value -----------------------------------
# Compare each algorithm with vs without other pathogen lags; use the SAME
# common targets as the overall comparison. This is a feature-set ablation.
uni <- common |> filter(model_id %in% paste0(c('ElasticNet','RandomForest','XGBoost'),'_Univariate')) |>
  transmute(across(all_of(keys)),observed,algorithm=sub('_Univariate$','',model_id),uni=prediction)
multi <- common |> filter(model_id %in% paste0(c('ElasticNet','RandomForest','XGBoost'),'_Multipathogen')) |>
  transmute(across(all_of(keys)),algorithm=sub('_Multipathogen$','',model_id),multi=prediction)
incremental <- inner_join(uni,multi,by=c(keys,'algorithm')) |>
  group_by(across(all_of(series_keys)),split,algorithm) |>
  summarise(n=n(),mae_uni=mean(abs(uni-observed)),mae_multi=mean(abs(multi-observed)),.groups='drop') |>
  mutate(improvement_pp=mae_uni-mae_multi,skill=if_else(mae_uni>0,1-mae_multi/mae_uni,NA_real_))
write_csv(incremental,file.path(out,'15_INCREMENTAL_MULTIPATHOGEN.csv'))

# 07. Prediction intervals ----------------------------------------------
# Coverage denominator = valid interval rows, NOT all forecasts. Point-only
# methods have no interval score. Interval score balances width and misses.
interval_rows <- bind_rows(
  common |> mutate(level=.80,lower=lower80,upper=upper80),
  common |> mutate(level=.95,lower=lower95,upper=upper95)) |>
  filter(is.finite(lower),is.finite(upper),lower<=upper) |>
  mutate(covered=observed>=lower & observed<=upper,width=upper-lower,
         interval_score=width+2/(1-level)*(pmax(lower-observed,0)+pmax(observed-upper,0)))
interval_metrics <- interval_rows |> group_by(across(all_of(series_keys)),split,model_id,level) |>
  summarise(n_interval=n(),coverage=mean(covered),mean_width_pp=mean(width),
            mean_interval_score=mean(interval_score),.groups='drop')
write_csv(interval_metrics,file.path(out,'16_INTERVAL_METRICS.csv'))

# 08. Provisional dashboard model registry -------------------------------
# The overall development winner is the default. Snapshot forecasts are
# NOT current forecasts: the snapshot may be stale. Do not imply a coherent
# trajectory when different horizon models were selected.
registry <- selection_audit |> filter(selection_type=='Overall') |>
  left_join(test |> select(all_of(series_keys),model_id,n,mae_pp,rmse_pp,bias_pp),by=c(series_keys,'model_id')) |>
  mutate(registry_status=if_else(status=='Selected','Provisional: retrospective only','Unavailable'))
future_selected <- combined |> filter(mode=='SnapshotFuture') |>
  inner_join(registry |> filter(status=='Selected'),by=c(series_keys,'model_id')) |>
  arrange(pathogen,horizon)
write_csv(registry,file.path(out,'17_MODEL_REGISTRY.csv'))
write_csv(future_selected,file.path(out,'18_SNAPSHOT_SELECTED_FORECASTS.csv'))

# 09. Figures -----------------------------------------------------------
# Keep the visualizations descriptive; never label the retrospective best
# model as a validated winner. Skill is relative, so comparisons across
# pathogens are more interpretable than raw MAE alone.
plot_data <- metrics_common |> filter(split=='Retrospective2026')
p1 <- ggplot(plot_data,aes(model_id,pathogen,fill=mae_pp))+
  geom_tile(color='white')+facet_wrap(~horizon,ncol=2)+
  scale_fill_viridis_c(option='C')+labs(title='Retrospective forecasting MAE',subtitle='Common targets; horizons in weeks',x=NULL,y=NULL,fill='MAE (pp)')+
  theme_minimal(base_size=12)+theme(axis.text.x=element_text(angle=55,hjust=1))
ggsave(file.path(out,'13_01_MAE_HEATMAP.png'),p1,width=13,height=9,dpi=300)
p2 <- ggplot(paired_summary,aes(factor(horizon),pathogen,fill=100*skill))+
  geom_tile(color='white')+geom_text(aes(label=ifelse(is.na(skill),'NA',sprintf('%.1f',100*skill))),size=3)+
  scale_fill_gradient2(low='#B44B36',mid='white',high='#247B86',midpoint=0)+
  labs(title='Development-selected ML vs statistical strategy',subtitle='Positive skill favors ML; matched retrospective targets',x='Horizon (weeks)',y=NULL,fill='Skill (%)')+theme_minimal(base_size=13)
ggsave(file.path(out,'13_02_LOCKED_STRATEGY_SKILL.png'),p2,width=8,height=6,dpi=300)
p3 <- ggplot(incremental |> filter(split=='Retrospective2026'),aes(factor(horizon),pathogen,fill=100*skill))+
  geom_tile(color='white')+facet_wrap(~algorithm)+scale_fill_gradient2(low='#B44B36',mid='white',high='#247B86',midpoint=0)+
  labs(title='Incremental multipathogen forecasting skill',x='Horizon (weeks)',y=NULL,fill='Skill (%)')+theme_minimal(base_size=12)
ggsave(file.path(out,'13_03_MULTIPATHOGEN_SKILL.png'),p3,width=12,height=6,dpi=300)
p4 <- ggplot(paired_errors |> filter(pathogen=='RSV'),aes(target_date))+
  geom_line(aes(y=observed,color='Observed'))+geom_line(aes(y=stat_pred,color='Selected statistical'))+
  geom_line(aes(y=ml_pred,color='Selected ML'))+geom_point(aes(y=observed,color='Observed'),size=1.4)+
  facet_wrap(~horizon,ncol=2)+labs(title='RSV: locked model forecasts versus observed positivity',subtitle='Matched retrospective targets; lines connect sampled dates',x=NULL,y='Positivity (%)',color=NULL)+theme_minimal(base_size=12)
ggsave(file.path(out,'13_04_RSV_MATCHED_FORECASTS.png'),p4,width=11,height=7,dpi=300)
p5 <- ggplot(interval_metrics |> filter(split=='Retrospective2026',pathogen=='RSV'),aes(horizon,coverage,color=model_id))+
  geom_hline(aes(yintercept=level),linetype=2)+geom_point()+geom_line()+facet_wrap(~level)+
  scale_x_continuous(breaks=horizons)+scale_y_continuous(limits=c(0,1))+labs(title='RSV prediction interval coverage',subtitle='Small evaluation samples; dashed lines show nominal levels',x='Horizon (weeks)',y='Observed coverage',color='Model')+theme_minimal(base_size=12)
if(nrow(interval_metrics |> filter(split=='Retrospective2026',pathogen=='RSV'))>0) ggsave(file.path(out,'13_05_RSV_INTERVAL_COVERAGE.png'),p5,width=9,height=5,dpi=300)

# 10. Documentation and quick validation --------------------------------
writeLines(c('Retrospective public surveillance evaluation; not prospective validation.',
 '2026 observations were explored in earlier scripts. Historical reporting delays and revisions are not reconstructed.',
 'Model selection is restricted to development outcomes before 2026-01-01; evaluation origins must be on or after that date.',
 'All-11 common support can exclude difficult targets; available-case metrics are supplementary.',
 'MAE differences and skill are descriptive; small and overlapping forecast samples limit inference.',
 'No formal superiority tests; no causal interpretation of multipathogen features.',
 'Prediction intervals are model-based and clipped in Script 11; ML intervals unavailable.',
 'Dashboard registry is provisional and must be monitored prospectively.',
 'Forecasts from the frozen snapshot are illustrative, not current observations.',
 'No statistical or ML models refitted by this script.'),file.path(out,'19_INTERPRETATION_NOTES.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'20_SESSION_INFO.txt'))
print(selection_audit |> count(selection_type,status))
print(horizon_summary,n=Inf)
print(paired_summary |> filter(pathogen=='RSV'),n=Inf,width=Inf)
message('Script 13 complete. Results: ',out)
#=======
# validation
# 01. Model selection completeness

selection_audit |>
  count(selection_type, status) |>
  print(n = Inf)


# 02. Statistical versus ML performance
# Across all nine pathogens

print(horizon_summary, n = Inf)


# 03. Pathogen-specific comparisons

print(paired_summary, n = Inf, width = Inf)


# 04. RSV final model comparisons

selected_test |>
  filter(pathogen == "RSV") |>
  arrange(horizon, selection_type) |>
  print(n = Inf, width = Inf)


# 05. Final provisional model registry

print(registry, n = Inf, width = Inf)


# 06. Model selection frequency

registry |>
  count(model_id, sort = TRUE) |>
  print(n = Inf)


# 07. Incremental multipathogen value

incremental |>
  filter(split == "Retrospective2026") |>
  group_by(algorithm, horizon) |>
  summarise(
    improved = sum(improvement_pp > 0),
    total = n(),
    mean_skill = mean(skill, na.rm = TRUE),
    .groups = "drop"
  ) |>
  print(n = Inf)





