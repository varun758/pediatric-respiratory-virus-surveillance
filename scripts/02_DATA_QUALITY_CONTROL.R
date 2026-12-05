# ============================================================
# Pediatric Respiratory Virus Surveillance
# 02_NVSN_DATA_QUALITY_CONTROL.R
# Run from the repository root after API extraction.
# Version 2.1: fix sequential summarise() flag masking.
# Diagnostic only: never modifies the original CSV files.
# ============================================================
library(dplyr)
library(readr)

dir.create('output/qc', recursive = TRUE, showWarnings = FALSE)
# Invalidate an earlier QC pass before starting a new review.
write_csv(tibble(check = 'QC not completed', count = 1L), 'output/qc/18_QC_DIAGNOSTICS.csv')

# 01. Read both NVSN files as character to preserve source values
nvsn_weekly <- read_csv('data/raw/06_NVSN_WEEKLY_PATHOGEN_DETECTIONS.csv', col_types = cols(.default = col_character()))
nvsn_historical <- read_csv('data/raw/07_NVSN_HISTORICAL_POSITIVITY.csv', col_types = cols(.default = col_character()))

# 02. Date coverage (date conversion only in memory)
nvsn_weekly$week_date <- as.Date(substr(nvsn_weekly$mmwr_week_end, 1, 10))
nvsn_historical$week_date <- as.Date(substr(nvsn_historical$mmwr_week_end, 1, 10))

# Small helper: handles an entirely missing date column safely
coverage <- function(label, dates) {
  valid <- dates[!is.na(dates)]
  tibble(dataset = label, rows = length(dates),
         first_date = if (length(valid)) min(valid) else as.Date(NA_character_),
         last_date = if (length(valid)) max(valid) else as.Date(NA_character_),
         distinct_dates = n_distinct(valid), missing_dates = sum(is.na(dates)))
}

date_coverage <- bind_rows(
  coverage('NVSN_WEEKLY', nvsn_weekly$week_date),
  coverage('NVSN_HISTORICAL', nvsn_historical$week_date))
print(date_coverage, n = Inf)
write_csv(date_coverage, 'output/qc/02_DATE_COVERAGE.csv')

# 03. NVSN weekly: inspect pathogen labels, enrollment and positivity
print(count(nvsn_weekly, pathogen), n = Inf)
nvsn_weekly <- nvsn_weekly |>
  mutate(enrollment = as.numeric(n_enrolled), positivity = as.numeric(pct_positive))

weekly_key_duplicates <- nvsn_weekly |>
  count(week_date, pathogen) |> filter(n > 1)
weekly_check <- nvsn_weekly |>
  group_by(week_date) |>
  summarise(rows = n(), pathogens = n_distinct(pathogen),
            enrollment_values = n_distinct(enrollment, na.rm = TRUE),
            missing_enrollment = sum(is.na(enrollment)),
            enrollment = if (enrollment_values == 1L && missing_enrollment == 0L) first(enrollment) else NA_real_,
            .groups = 'drop')
weekly_invalid <- nvsn_weekly |>
  filter(is.na(week_date) | is.na(positivity) | positivity < 0 | positivity > 100 |
           is.na(enrollment) | enrollment < 0 | enrollment != floor(enrollment))
print(weekly_check, n = Inf)
print(weekly_key_duplicates)
print(weekly_invalid)
write_csv(weekly_check, 'output/qc/03_NVSN_WEEKLY_ENROLLMENT_CHECK.csv')
write_csv(weekly_key_duplicates, 'output/qc/04_NVSN_WEEKLY_DUPLICATE_KEYS.csv')
write_csv(weekly_invalid, 'output/qc/05_NVSN_WEEKLY_INVALID.csv')

# 04. NVSN historical: preserve footnotes and age labels
nvsn_historical <- nvsn_historical |>
  mutate(positivity = as.numeric(pct_positive),
         small_denominator = grepl('fewer than 10', coalesce(footnote, ''), ignore.case = TRUE))
print(count(nvsn_historical, pathogen), n = Inf)
print(count(nvsn_historical, age_group), n = Inf)
footnotes <- nvsn_historical |> count(footnote, sort = TRUE)
print(footnotes, n = Inf)
historical_keys <- nvsn_historical |>
  count(week_date, pathogen, age_group) |> filter(n > 1)
historical_invalid <- nvsn_historical |>
  filter(is.na(week_date) | (!is.na(pct_positive) & is.na(positivity)) |
           (!is.na(positivity) & (positivity < 0 | positivity > 100)))
historical_qc <- nvsn_historical |>
  group_by(age_group, pathogen) |>
  summarise(rows = n(), weeks = n_distinct(week_date, na.rm = TRUE),
            missing_positivity = sum(is.na(positivity)),
            # Calculate intersections using the original logical flag.
            # summarise() evaluates sequentially: aggregate the flag last.
            small_denominator_missing = sum(small_denominator & is.na(positivity)),
            other_footnote = sum(!is.na(footnote) & !small_denominator),
            small_denominator = sum(small_denominator),
            .groups = 'drop')
print(historical_qc, n = Inf)
print(historical_keys)
write_csv(footnotes, 'output/qc/06_NVSN_HISTORICAL_FOOTNOTES.csv')
write_csv(historical_qc, 'output/qc/07_NVSN_HISTORICAL_AGE_PATHOGEN_QC.csv')
write_csv(historical_keys, 'output/qc/08_NVSN_HISTORICAL_DUPLICATE_KEYS.csv')
write_csv(historical_invalid, 'output/qc/09_NVSN_HISTORICAL_INVALID.csv')

# 05. EXTRA CHECKS: calendar, labels and observation grid
expected_pathogens <- c("Adenovirus", "EV-D68", "HCOV", "HMPV", "Influenza", "PIV", "RSV", "RV/EV", "SARS-CoV-2")
expected_ages <- c("All", "0-11 months", "12-59 months", "5-17 years", "--- 0-2 months", "--- 3-5 months", "--- 6-11 months", "--- 12-23 months", "--- 24-59 months", "--- 5-11 years", "--- 12-17 years")
historical_grid <- nvsn_historical |>
  group_by(week_date) |>
  summarise(rows = n(), pathogens = n_distinct(pathogen), ages = n_distinct(age_group), .groups = "drop")
weekly_dates <- sort(unique(na.omit(nvsn_weekly$week_date)))
historical_dates <- sort(unique(na.omit(nvsn_historical$week_date)))

# Explicit intersection check resolves earlier inconsistent console output.
missing_flag_check <- nvsn_historical |>
  count(small_denominator, missing_positivity = is.na(positivity))
print(missing_flag_check)
stopifnot(all(historical_qc$small_denominator_missing <= historical_qc$small_denominator),
          all(historical_qc$small_denominator_missing <= historical_qc$missing_positivity))
write_csv(missing_flag_check, "output/qc/10_NVSN_MISSING_FLAG_INTERSECTION.csv")
write_csv(historical_grid, "output/qc/11_NVSN_HISTORICAL_GRID.csv")

qc_diagnostics <- tibble(
  check = c("Weekly duplicate keys", "Weekly inconsistent enrollment or pathogen coverage", "Weekly invalid rows", "Historical duplicate keys", "Historical invalid rows", "Historical incomplete grid", "Weekly date gaps", "Historical date gaps", "Non-Saturday dates", "Unexpected pathogen labels", "Unexpected age labels", "Unknown footnotes"),
  count = c(nrow(weekly_key_duplicates),
            sum(weekly_check$rows != 9 | weekly_check$pathogens != 9 | weekly_check$enrollment_values != 1 | weekly_check$missing_enrollment > 0),
            nrow(weekly_invalid), nrow(historical_keys), nrow(historical_invalid),
            sum(historical_grid$rows != 99 | historical_grid$pathogens != 9 | historical_grid$ages != 11),
            sum(as.numeric(diff(weekly_dates)) != 7), sum(as.numeric(diff(historical_dates)) != 7),
            sum(as.POSIXlt(weekly_dates)$wday != 6) + sum(as.POSIXlt(historical_dates)$wday != 6),
            sum(!nvsn_weekly$pathogen %in% expected_pathogens) + sum(!nvsn_historical$pathogen %in% expected_pathogens),
            sum(!nvsn_historical$age_group %in% expected_ages),
            sum(!is.na(nvsn_historical$footnote) & !nvsn_historical$small_denominator))
)
print(qc_diagnostics, n = Inf)
write_csv(qc_diagnostics, "output/qc/18_QC_DIAGNOSTICS.csv")
stopifnot(all(qc_diagnostics$count == 0))
qc_files <- c("data/raw/06_NVSN_WEEKLY_PATHOGEN_DETECTIONS.csv", "data/raw/07_NVSN_HISTORICAL_POSITIVITY.csv")
write_csv(tibble(file = qc_files, md5 = unname(tools::md5sum(qc_files))), "output/qc/26_NVSN_QC_FINGERPRINTS.csv")
# Missing positivity and known small-denominator flags are not QC failures.

