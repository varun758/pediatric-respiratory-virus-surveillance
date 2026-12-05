# ============================================================
# PROJECT: Pediatric respiratory virus surveillance
# SCRIPT: 04_NVSN_EXPLORATORY_ANALYSIS.R
# PURPOSE: Descriptive epidemiology and enrollment monitoring
# Run from repository root after script 03.
# No loops or custom functions. No raw data are overwritten.
# ============================================================

# 01. PACKAGES
# install.packages(c("dplyr", "readr", "ggplot2"))
library(dplyr)
library(readr)
library(ggplot2)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# 02. LOAD DATA
weekly <- read_csv("data/processed/NVSN_WEEKLY_PATHOGENS.csv", show_col_types = FALSE)
enrollment <- read_csv("data/processed/NVSN_WEEKLY_ENROLLMENT.csv", show_col_types = FALSE)
historical <- read_csv("data/processed/NVSN_HISTORICAL_COMPLETE.csv", show_col_types = FALSE)

weekly$week_date <- as.Date(weekly$week_date)
enrollment$week_date <- as.Date(enrollment$week_date)
historical$week_date <- as.Date(historical$week_date)

stopifnot(!anyNA(historical$week_date), !anyNA(historical$small_denominator),
          !anyNA(enrollment$enrollment),
          anyDuplicated(enrollment$week_date) == 0,
          anyDuplicated(historical[c("week_date", "pathogen", "age_group")]) == 0,
          all(is.na(historical$positivity) | between(historical$positivity, 0, 100)))

# 03. ANALYSIS GROUPS
# Keep excluded weeks as NA for plots so lines do not bridge gaps.
# The raw reported positivity remains available for sensitivity analysis.
historical <- historical |>
  mutate(primary_positivity = if_else(small_denominator, NA_real_, positivity))

overall <- historical |> filter(age_group == "All")
broad <- historical |>
  filter(age_group %in% c("0-11 months", "12-59 months", "5-17 years")) |>
  mutate(age_group = factor(age_group, levels = c("0-11 months", "12-59 months", "5-17 years")))
detailed <- historical |>
  filter(age_group %in% c("0-2 months", "3-5 months", "6-11 months", "12-23 months", "24-59 months", "5-11 years", "12-17 years")) |>
  mutate(age_group = factor(age_group, levels = c("0-2 months", "3-5 months", "6-11 months", "12-23 months", "24-59 months", "5-11 years", "12-17 years")))

# 04. TABLE 1: ENROLLMENT (one record per week)
enrollment_summary <- enrollment |>
  summarise(weeks = n(), total_reported_enrollments = sum(enrollment),
            mean_weekly = mean(enrollment), median_weekly = median(enrollment),
            sd_weekly = sd(enrollment), min_weekly = min(enrollment), max_weekly = max(enrollment))
print(enrollment_summary)
write_csv(enrollment_summary, "output/tables/01_ENROLLMENT_SUMMARY.csv")

# 05. TABLE 2: PATHOGEN POSITIVITY
# These are summaries of weekly percentages, NOT pooled positivity rates.
# Each eligible week receives equal weight; testing denominators are unavailable.
pathogen_summary <- overall |>
  group_by(pathogen) |>
  summarise(total_weeks = n(), eligible_weeks = sum(!is.na(primary_positivity)),
            missing_weeks = sum(is.na(positivity)), flagged_weeks = sum(small_denominator),
            mean_weekly_pct = mean(primary_positivity, na.rm = TRUE),
            median_weekly_pct = median(primary_positivity, na.rm = TRUE),
            q1_pct = quantile(primary_positivity, 0.25, na.rm = TRUE),
            q3_pct = quantile(primary_positivity, 0.75, na.rm = TRUE), .groups = "drop") |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))
print(pathogen_summary, n = Inf)
write_csv(pathogen_summary, "output/tables/02_PATHOGEN_SUMMARY.csv")

# 06. TABLE 3: AGE-SPECIFIC POSITIVITY (nonoverlapping broad groups)
age_summary <- broad |>
  group_by(pathogen, age_group) |>
  summarise(total_weeks = n(), eligible_weeks = sum(!is.na(primary_positivity)),
            flagged_weeks = sum(small_denominator),
            mean_weekly_pct = mean(primary_positivity, na.rm = TRUE),
            median_weekly_pct = median(primary_positivity, na.rm = TRUE), .groups = "drop") |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))
write_csv(age_summary, "output/tables/03_BROAD_AGE_SUMMARY.csv")

# 07. TABLE 4: SEASONAL SUMMARY AND PEAKS
# July-June seasons are provisional. First and last seasons may be incomplete.
# Count expected Saturdays to identify incomplete surveillance seasons.
season_summary <- overall |>
  group_by(pathogen, season) |>
  summarise(first_week = min(week_date), last_week = max(week_date),
            observed_weeks = n_distinct(week_date),
            eligible_weeks = sum(!is.na(primary_positivity)),
            mean_weekly_pct = mean(primary_positivity, na.rm = TRUE), .groups = "drop") |>
  mutate(season_start = as.Date(paste0(substr(season, 1, 4), "-07-01")),
         season_end = as.Date(paste0(substr(season, 6, 9), "-06-30")),
         first_saturday = season_start + (6L - as.POSIXlt(season_start)$wday) %% 7L,
         expected_weeks = as.integer(season_end - first_saturday) %/% 7L + 1L,
         complete_calendar_coverage = observed_weeks == expected_weeks,
         complete_eligible_coverage = eligible_weeks == expected_weeks)
# Peak is first date in case of ties; only observed eligible weeks are considered.
peaks <- overall |> filter(!is.na(primary_positivity)) |>
  arrange(week_date) |> group_by(pathogen, season) |>
  slice_max(primary_positivity, n = 1, with_ties = FALSE) |> ungroup() |>
  transmute(pathogen, season, peak_week = week_date, peak_pct = primary_positivity)
season_summary <- left_join(season_summary, peaks, by = c("pathogen", "season"))
write_csv(season_summary, "output/tables/04_SEASONAL_SUMMARY.csv", na = "")

# 08. TABLE 5: SENSITIVITY TO SMALL DENOMINATOR EXCLUSION
# Compare means of weekly values, not participant-weighted estimates.
sensitivity <- historical |>
  group_by(pathogen, age_group) |>
  summarise(weeks_with_values = sum(!is.na(positivity)),
            primary_weeks = sum(!is.na(primary_positivity)),
            flagged_with_values = sum(small_denominator & !is.na(positivity)),
            mean_all_weekly_pct = mean(positivity, na.rm = TRUE),
            mean_primary_weekly_pct = mean(primary_positivity, na.rm = TRUE), .groups = "drop") |>
  mutate(difference_pp = mean_primary_weekly_pct - mean_all_weekly_pct)
write_csv(sensitivity, "output/tables/05_SMALL_DENOMINATOR_SENSITIVITY.csv")

# 09. FIGURE SETTINGS
# Consistent readable style without background grid.
theme_set(theme_bw(base_size = 15) +
            theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"),
                  plot.title = element_text(face = "bold"), legend.position = "bottom"))

# 10. FIGURE 1: WEEKLY ENROLLMENT
p1 <- ggplot(enrollment, aes(week_date, enrollment)) +
  geom_line(color = "#2166AC", linewidth = 0.9) + geom_point(color = "#2166AC", size = 1.6) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b %Y") +
  labs(title = "Weekly NVSN enrollment", x = NULL, y = "Reported enrollments")
ggsave("output/figures/01_WEEKLY_ENROLLMENT.png", p1, width = 12, height = 5, dpi = 300)

# 11. FIGURE 2: NINE PATHOGENS, ALL AGES
p2 <- ggplot(overall, aes(week_date, primary_positivity)) +
  geom_line(color = "#2166AC", linewidth = 0.6) +
  facet_wrap(~ pathogen, ncol = 3) +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  labs(title = "Historical respiratory virus positivity", x = NULL, y = "Weekly positivity (%)",
       caption = "CDC NVSN; weeks with missing positivity or flagged small denominators omitted.")
ggsave("output/figures/02_HISTORICAL_PATHOGENS.png", p2, width = 15, height = 10, dpi = 300)

# 12. FIGURE 3: PATHOGEN HEATMAP
p3 <- ggplot(overall, aes(week_date, pathogen, fill = primary_positivity)) +
  geom_tile(width = 7) + scale_fill_viridis_c(na.value = "grey85", name = "Positivity (%)") +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(title = "Weekly respiratory virus activity", x = NULL, y = NULL,
       caption = "Grey = missing or small-denominator observation.")
ggsave("output/figures/03_PATHOGEN_HEATMAP.png", p3, width = 15, height = 6, dpi = 300)

# Use the same broad age palette throughout the project.
age_colors <- c("0-11 months" = "#D55E00", "12-59 months" = "#009E73", "5-17 years" = "#0072B2")

# 13. FIGURES 4 AND 5: AGE-SPECIFIC RSV AND INFLUENZA
p4 <- broad |> filter(pathogen == "RSV") |>
  ggplot(aes(week_date, primary_positivity, color = age_group)) + geom_line(linewidth = 0.7) +
  scale_color_manual(values = age_colors) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(title = "RSV positivity by age group", x = NULL, y = "Weekly positivity (%)", color = "Age group")
ggsave("output/figures/04_RSV_BY_AGE.png", p4, width = 13, height = 6, dpi = 300)
p5 <- broad |> filter(pathogen == "Influenza") |>
  ggplot(aes(week_date, primary_positivity, color = age_group)) + geom_line(linewidth = 0.7) +
  scale_color_manual(values = age_colors) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(title = "Influenza positivity by age group", x = NULL, y = "Weekly positivity (%)", color = "Age group")
ggsave("output/figures/05_INFLUENZA_BY_AGE.png", p5, width = 13, height = 6, dpi = 300)

# 14. FIGURE 6: RECENT PATHOGEN ACTIVITY
p6 <- ggplot(weekly, aes(week_date, positivity)) + geom_line(color = "#2166AC", linewidth = 0.8) +
  facet_wrap(~ pathogen, ncol = 3) + scale_x_date(date_breaks = "3 months", date_labels = "%b %Y") +
  labs(title = "Recent NVSN respiratory virus activity", x = NULL, y = "Weekly positivity (%)")
ggsave("output/figures/06_RECENT_PATHOGENS.png", p6, width = 15, height = 10, dpi = 300)

# 15. FIGURE 7: DETAILED RSV AGE GROUPS (secondary analysis)
p7 <- detailed |> filter(pathogen == "RSV") |>
  ggplot(aes(week_date, primary_positivity)) + geom_line(color = "#2166AC", linewidth = 0.7) +
  facet_wrap(~ age_group, ncol = 2) + scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  labs(title = "RSV positivity in detailed pediatric age groups", x = NULL, y = "Weekly positivity (%)")
ggsave("output/figures/07_RSV_DETAILED_AGE.png", p7, width = 12, height = 12, dpi = 300)

# 16. NEW: ALL NINE PATHOGENS BY AGE
# Broad groups are nonoverlapping; detailed groups are a separate analysis.
p_age_all <- ggplot(broad, aes(week_date, primary_positivity, color = age_group)) +
  geom_line(linewidth = 0.55) + facet_wrap(~ pathogen, ncol = 3) +
  scale_color_manual(values = age_colors) +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  labs(title = "Respiratory virus positivity by broad pediatric age group",
       x = NULL, y = "Weekly positivity (%)", color = "Age group",
       caption = "CDC NVSN; missing and small-denominator weeks are not imputed.")
ggsave("output/figures/07A_ALL_PATHOGENS_BY_AGE.png", p_age_all, width = 16, height = 11, dpi = 300)

detailed_summary <- detailed |>
  group_by(pathogen, age_group) |>
  summarise(weeks = n(), eligible_weeks = sum(!is.na(primary_positivity)),
            mean_weekly_pct = if (eligible_weeks > 0) mean(primary_positivity, na.rm = TRUE) else NA_real_,
            median_weekly_pct = if (eligible_weeks > 0) median(primary_positivity, na.rm = TRUE) else NA_real_, .groups = "drop")
write_csv(detailed_summary, "output/tables/03A_DETAILED_AGE_SUMMARY.csv")

# 17. REVIEW
print(age_summary, n = Inf)
print(season_summary, n = Inf)
print(p1)
print(p2)
cat("EDA complete. Review output/tables and output/figures.\n")
# END. No inferential tests, forecasting or causal claims in this script.

