# ============================================================
# PROJECT: PEDIATRIC RESPIRATORY VIRUS SURVEILLANCE
# SCRIPT: 03_NVSN_DATA_PREPROCESSING.R
# PURPOSE: Prepare NVSN datasets for epidemiological analysis
# Run from the repository root after scripts 01 and 02.
# ============================================================

# 01. LOAD PACKAGES
library(dplyr)
library(readr)

# 02. CREATE OUTPUT FOLDERS
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("output/qc", recursive = TRUE, showWarnings = FALSE)

# 03. LOAD RAW DATA
nvsn_weekly <- read_csv(
  "data/raw/06_NVSN_WEEKLY_PATHOGEN_DETECTIONS.csv",
  col_types = cols(.default = col_character())
)
nvsn_historical <- read_csv(
  "data/raw/07_NVSN_HISTORICAL_POSITIVITY.csv",
  col_types = cols(.default = col_character())
)

# 03A. Confirm NVSN QC passed before preprocessing
qc_gate <- read_csv("output/qc/18_QC_DIAGNOSTICS.csv", show_col_types = FALSE)
stopifnot(nrow(qc_gate) == 12, all(qc_gate$count == 0))
qc_fingerprints <- read_csv("output/qc/26_NVSN_QC_FINGERPRINTS.csv", show_col_types = FALSE)
stopifnot(identical(qc_fingerprints$md5, unname(tools::md5sum(qc_fingerprints$file))))

# 04. PREPARE WEEKLY NVSN DATA
nvsn_weekly_clean <- nvsn_weekly |>
  mutate(
    week_date = as.Date(substr(mmwr_week_end, 1, 10)),
    year = as.integer(format(week_date, "%Y")),
    week = as.integer(mmwr_week),
    enrollment = as.numeric(n_enrolled),
    positivity = as.numeric(pct_positive)
  ) |>
  select(week_date, year, week, pathogen, enrollment, positivity) |>
  arrange(week_date, pathogen)

# 05. PREPARE ENROLLMENT DATA
# Enrollment repeats across pathogens. Count it once per week.
nvsn_enrollment <- nvsn_weekly_clean |>
  select(week_date, year, week, enrollment) |>
  distinct() |>
  arrange(week_date)

stopifnot(anyDuplicated(nvsn_enrollment$week_date) == 0,
          !anyNA(nvsn_enrollment$week_date),
          !anyNA(nvsn_enrollment$enrollment))

enrollment_summary <- nvsn_enrollment |>
  summarise(
    reporting_weeks = n(),
    total_enrollment = sum(enrollment),
    mean_weekly = mean(enrollment),
    median_weekly = median(enrollment),
    sd_weekly = sd(enrollment),
    min_weekly = min(enrollment),
    max_weekly = max(enrollment)
  )
print(enrollment_summary)

# 06. PREPARE HISTORICAL NVSN DATA
# year is calendar year, not MMWR year.
# July-June season definition is provisional, not an official CDC definition.
nvsn_historical_clean <- nvsn_historical |>
  mutate(
    week_date = as.Date(substr(mmwr_week_end, 1, 10)),
    year = as.integer(format(week_date, "%Y")),
    month = as.integer(format(week_date, "%m")),
    week = as.integer(mmwr_week),
    positivity = as.numeric(pct_positive),
    age_group = trimws(sub("^---", "", age_group)),
    small_denominator = grepl("fewer than 10", coalesce(footnote, ""),
                              ignore.case = TRUE),
    season_start = if_else(month >= 7, year, year - 1L),
    season = paste0(season_start, "-", season_start + 1L)
  ) |>
  select(week_date, year, month, week, season, pathogen, age_group,
         positivity, small_denominator, footnote) |>
  arrange(week_date, pathogen, age_group)

# 07. VERIFY MISSINGNESS AND SMALL DENOMINATORS
historical_missing_qc <- nvsn_historical_clean |>
  count(pathogen, small_denominator, missing_positivity = is.na(positivity))
print(historical_missing_qc, n = Inf)

# Inspect SARS-CoV-2 missing dates (empty table if none).
sars_missing_dates <- nvsn_historical_clean |>
  filter(pathogen == "SARS-CoV-2", is.na(positivity)) |>
  distinct(week_date) |>
  arrange(week_date)
print(sars_missing_dates)

# Confirm unique observation keys and valid dates/percentages.
stopifnot(!anyNA(nvsn_historical_clean$week_date),
          anyDuplicated(nvsn_historical_clean[c("week_date", "pathogen", "age_group")]) == 0,
          all(is.na(nvsn_historical_clean$positivity) |
                (nvsn_historical_clean$positivity >= 0 & nvsn_historical_clean$positivity <= 100)))

# 08. OVERALL ANALYSIS DATASET
nvsn_overall <- nvsn_historical_clean |>
  filter(age_group == "All")

# 09. BROAD AGE GROUPS
nvsn_age_broad <- nvsn_historical_clean |>
  filter(age_group %in% c("0-11 months", "12-59 months", "5-17 years")) |>
  mutate(age_group = factor(age_group,
                            levels = c("0-11 months", "12-59 months", "5-17 years")))

# 10. DETAILED AGE GROUPS
nvsn_age_detailed <- nvsn_historical_clean |>
  filter(age_group %in% c("0-2 months", "3-5 months", "6-11 months",
                          "12-23 months", "24-59 months", "5-11 years", "12-17 years")) |>
  mutate(age_group = factor(age_group,
                            levels = c("0-2 months", "3-5 months", "6-11 months", "12-23 months",
                                       "24-59 months", "5-11 years", "12-17 years")))

# 11. PRIMARY ANALYSIS DATASETS
# Provisional rule: exclude missing positivity and flagged small denominators.
# Keep all observations in the complete dataset for sensitivity analyses.
# Do not replace missing positivity with zero or pool overlapping age groups.
nvsn_overall_primary <- nvsn_overall |>
  filter(!is.na(positivity), !small_denominator)
nvsn_age_broad_primary <- nvsn_age_broad |>
  filter(!is.na(positivity), !small_denominator)
nvsn_age_detailed_primary <- nvsn_age_detailed |>
  filter(!is.na(positivity), !small_denominator)

# 12. FINAL QC SUMMARY
preprocessing_qc <- tibble(
  dataset = c("Weekly pathogen data", "Weekly enrollment", "Historical complete",
              "Overall complete", "Broad age groups complete", "Detailed age groups complete",
              "Overall primary", "Broad age groups primary", "Detailed age groups primary"),
  rows = c(nrow(nvsn_weekly_clean), nrow(nvsn_enrollment), nrow(nvsn_historical_clean),
           nrow(nvsn_overall), nrow(nvsn_age_broad), nrow(nvsn_age_detailed),
           nrow(nvsn_overall_primary), nrow(nvsn_age_broad_primary), nrow(nvsn_age_detailed_primary))
)
print(preprocessing_qc, n = Inf)
stopifnot(nrow(nvsn_overall) + nrow(nvsn_age_broad) + nrow(nvsn_age_detailed) ==
            nrow(nvsn_historical_clean))

# 12A. Preserve explicit exclusion reasons and verify intersection
exclusion_audit <- nvsn_historical_clean |>
  mutate(reason = case_when(
    is.na(positivity) & small_denominator ~ "Both",
    is.na(positivity) ~ "Missing positivity",
    small_denominator ~ "Small denominator",
    TRUE ~ "Eligible")) |>
  count(pathogen, age_group, reason)
print(exclusion_audit, n = 20)
write_csv(exclusion_audit, "output/qc/25_NVSN_EXCLUSION_AUDIT.csv")

# 13. EXPORT PROCESSED DATASETS AND QC REPORTS
write_csv(nvsn_weekly_clean, "data/processed/NVSN_WEEKLY_PATHOGENS.csv")
write_csv(nvsn_enrollment, "data/processed/NVSN_WEEKLY_ENROLLMENT.csv")
write_csv(nvsn_historical_clean, "data/processed/NVSN_HISTORICAL_COMPLETE.csv")
write_csv(nvsn_overall_primary, "data/processed/NVSN_OVERALL_PRIMARY.csv")
write_csv(nvsn_age_broad_primary, "data/processed/NVSN_AGE_BROAD_PRIMARY.csv")
write_csv(nvsn_age_detailed_primary, "data/processed/NVSN_AGE_DETAILED_PRIMARY.csv")
write_csv(preprocessing_qc, "output/qc/19_NVSN_PREPROCESSING_SUMMARY.csv")
write_csv(historical_missing_qc, "output/qc/20_NVSN_MISSINGNESS_CHECK.csv")
write_csv(enrollment_summary, "output/qc/21_NVSN_ENROLLMENT_SUMMARY.csv")
write_csv(sars_missing_dates, "output/qc/22_NVSN_SARS_MISSING_DATES.csv")

# END OF SCRIPT. Raw files are unchanged.

