# ============================================================
# PROJECT: Pediatric respiratory virus surveillance
# SCRIPT: 05_NVSN_SEASONALITY_ANALYSIS.R
# PURPOSE: Seasonal epidemiology of nine respiratory viruses
# Version 3: retains continuous RSV episodes; expands multipathogen plots.
# Run from repository root after script 03 (script 04 optional).
# No loops or custom functions. Raw data remain unchanged.
# ============================================================

# 01. PACKAGES AND OUTPUT FOLDERS
# install.packages(c("dplyr", "readr", "ggplot2"))
library(dplyr)
library(readr)
library(ggplot2)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("output/qc", recursive = TRUE, showWarnings = FALSE)

# 02. LOAD COMPLETE DATA (preserves missing and flagged weeks)
historical <- read_csv("data/processed/NVSN_HISTORICAL_COMPLETE.csv",
                       show_col_types = FALSE)
historical$week_date <- as.Date(historical$week_date)
stopifnot(!anyNA(historical$week_date),
          !anyNA(historical$small_denominator),
          anyDuplicated(historical[c("week_date", "pathogen", "age_group")]) == 0,
          all(is.na(historical$positivity) | between(historical$positivity, 0, 100)))

# 03. DEFINE SEASONS AND ANALYSIS GROUPS
# July-June is our provisional analytical season, not a CDC definition.
# Season week 1 is the first Saturday on or after July 1.
# Only overall and three nonoverlapping broad age categories are used.
# Never pool overall and age-specific percentages.
seasonal <- historical |>
  filter(age_group %in% c("All", "0-11 months", "12-59 months", "5-17 years")) |>
  mutate(
    age_group = factor(age_group, levels = c("All", "0-11 months", "12-59 months", "5-17 years")),
    season_start = as.Date(paste0(substr(season, 1, 4), "-07-01")),
    season_end = as.Date(paste0(substr(season, 6, 9), "-06-30")),
    first_saturday = season_start + (6L - as.POSIXlt(season_start)$wday) %% 7L,
    expected_weeks = as.integer((season_end - first_saturday) / 7) + 1L,
    season_week = as.integer((week_date - first_saturday) / 7) + 1L,
    primary_pct = if_else(small_denominator, NA_real_, positivity)
  ) |>
  arrange(pathogen, age_group, week_date)
stopifnot(all(as.POSIXlt(seasonal$week_date)$wday == 6L),
          all(seasonal$season_week >= 1L & seasonal$season_week <= seasonal$expected_weeks))

# 04. FOUR-WEEK TRAILING MOVING AVERAGE
# Requires four consecutive eligible weeks. No interpolation or future data.
# Calculated across season boundaries to preserve chronological continuity.
seasonal <- seasonal |>
  group_by(pathogen, age_group) |>
  mutate(
    moving_average_4wk = if_else(
      as.numeric(week_date - lag(week_date, 3)) == 21 &
        as.numeric(week_date - lag(week_date, 2)) == 14 &
        as.numeric(week_date - lag(week_date)) == 7,
      (primary_pct + lag(primary_pct) + lag(primary_pct, 2) + lag(primary_pct, 3)) / 4,
      NA_real_)
  ) |>
  ungroup()

# 05. SEASONAL COVERAGE AND DESCRIPTIVE METRICS
# Weekly percentages are equally weighted; patient denominators unavailable.
# Peak is the maximum observed eligible week, not necessarily the true peak.
# For tied peaks, the earliest eligible week is selected below.
season_metrics <- seasonal |>
  group_by(pathogen, age_group, season) |>
  summarise(
    expected_weeks = first(expected_weeks),
    observed_weeks = n_distinct(week_date),
    eligible_weeks = sum(!is.na(primary_pct)),
    missing_weeks = sum(is.na(positivity)),
    small_denominator_weeks = sum(small_denominator),
    mean_weekly_pct = if (eligible_weeks > 0) mean(primary_pct, na.rm = TRUE) else NA_real_,
    median_weekly_pct = if (eligible_weeks > 0) median(primary_pct, na.rm = TRUE) else NA_real_,
    peak_pct = if (eligible_weeks > 0) max(primary_pct, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  ) |>
  mutate(complete_calendar = observed_weeks == expected_weeks,
         eligible_coverage_pct = 100 * eligible_weeks / expected_weeks,
         complete_eligible = eligible_weeks == expected_weeks)

peak_dates <- seasonal |>
  filter(!is.na(primary_pct)) |>
  group_by(pathogen, age_group, season) |>
  slice_max(primary_pct, n = 1, with_ties = TRUE) |>
  slice_min(week_date, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(pathogen, age_group, season, peak_date = week_date, peak_season_week = season_week)

# 06. AREA UNDER WEEKLY POSITIVITY CURVE (trapezoidal method)
# Units: percentage-point weeks, NOT incidence or number of infections.
# Only compute a full-season AUC when every expected week is eligible.
auc_summary <- seasonal |>
  group_by(pathogen, age_group, season) |>
  arrange(week_date, .by_group = TRUE) |>
  mutate(interval_days = as.numeric(week_date - lag(week_date)),
         area = if_else(interval_days == 7,
                        (primary_pct + lag(primary_pct)) / 2, NA_real_)) |>
  summarise(valid_intervals = sum(!is.na(area)),
            observed_auc = sum(area, na.rm = TRUE), .groups = "drop")

season_metrics <- season_metrics |>
  left_join(peak_dates, by = c("pathogen", "age_group", "season")) |>
  left_join(auc_summary, by = c("pathogen", "age_group", "season")) |>
  mutate(full_season_auc = if_else(complete_eligible & valid_intervals == expected_weeks - 1L,
                                   observed_auc, NA_real_)) |>
  select(-observed_auc) |>
  arrange(pathogen, age_group, season)
write_csv(season_metrics, "output/tables/06_SEASONAL_METRICS.csv")

# 07. EXPLORATORY RSV ACTIVITY EPISODES (REVISED)
# Analyze continuous weekly series, not separate July-June seasons.
# Two consecutive weeks >= threshold confirm onset; two consecutive
# weeks below threshold confirm cessation. One isolated low week does
# not end an episode. Missing/flagged weeks and date gaps break the series.
# An episode without confirmed low weeks before/after is censored.
# Thresholds are exploratory, NOT official CDC epidemic definitions.
rsv <- seasonal |> filter(pathogen == "RSV")
threshold_data <- bind_rows(mutate(rsv, threshold = 3),
                            mutate(rsv, threshold = 5),
                            mutate(rsv, threshold = 10)) |>
  group_by(age_group, threshold) |>
  arrange(week_date, .by_group = TRUE) |>
  mutate(
    # Start a new segment at missing observations or calendar gaps.
    new_segment = row_number() == 1L | is.na(primary_pct) |
      is.na(lag(primary_pct)) |
      coalesce(as.numeric(week_date - lag(week_date)) != 7, TRUE),
    segment = cumsum(new_segment)
  ) |>
  ungroup() |>
  filter(!is.na(primary_pct)) |>
  group_by(age_group, threshold, segment) |>
  arrange(week_date, .by_group = TRUE) |>
  mutate(
    above = primary_pct >= threshold,
    # Mark the FIRST week of a confirmed high or low pair.
    pair_state = case_when(
      above & lead(above, default = FALSE) ~ 1L,
      !above & !lead(above, default = TRUE) ~ 0L,
      TRUE ~ NA_integer_
    ),
    # Carry the latest confirmed state forward (no interpolation).
    last_pair = cummax(if_else(!is.na(pair_state), row_number(), 0L)),
    state = if_else(last_pair == 0L, NA_integer_,
                    pair_state[pmax(last_pair, 1L)]),
    previous_state = lag(state),
    onset_flag = coalesce(state == 1L, FALSE) &
      !coalesce(previous_state == 1L, FALSE),
    episode = cumsum(onset_flag),
    # A low pair after an active episode confirms its end.
    end_confirmed = coalesce(state == 1L & lead(state) == 0L, FALSE),
    left_confirmed = onset_flag & coalesce(previous_state == 0L, FALSE)
  ) |>
  ungroup()

# One row per sustained episode. Multiple episodes per season are allowed.
# For censored episodes, observed dates describe the available active span
# only; the true onset/end and duration are not claimed.
rsv_timing <- threshold_data |>
  filter(state == 1L) |>
  group_by(age_group, threshold, segment, episode) |>
  summarise(
    observed_start = min(week_date[above]),
    observed_end = max(week_date[above]),
    onset_confirmed = any(left_confirmed),
    cessation_confirmed = any(end_confirmed),
    peak_pct = max(primary_pct),
    above_threshold_weeks = sum(above),
    .groups = "drop"
  ) |>
  mutate(
    onset = if_else(onset_confirmed, observed_start, as.Date(NA_character_)),
    end = if_else(cessation_confirmed, observed_end, as.Date(NA_character_)),
    observed_span_weeks = as.numeric(observed_end - observed_start) / 7 + 1,
    duration_weeks = if_else(onset_confirmed & cessation_confirmed,
                             observed_span_weeks, NA_real_),
    timing_status = case_when(
      onset_confirmed & cessation_confirmed ~ "Estimable",
      !onset_confirmed & !cessation_confirmed ~ "Both boundaries uncertain",
      !onset_confirmed ~ "Onset uncertain",
      TRUE ~ "End uncertain"
    )
  ) |>
  arrange(age_group, threshold, observed_start)
write_csv(rsv_timing, "output/tables/07_RSV_THRESHOLD_TIMING.csv")

# Separate coverage audit: a season with no confirmed episode is not
# necessarily disease-free. Count weeks belonging to confirmed active
# spans, including spans that started in a previous season.
timing_coverage <- threshold_data |>
  group_by(age_group, threshold, season) |>
  summarise(eligible_weeks = n(),
            active_state_weeks = sum(state == 1L, na.rm = TRUE),
            episode_starts = sum(onset_flag), .groups = "drop")
write_csv(timing_coverage, "output/qc/24_RSV_THRESHOLD_COVERAGE.csv")

# 08. YEAR-TO-YEAR PEAK DIFFERENCES
# Only compare consecutive seasons with complete eligible coverage.
peak_changes <- season_metrics |>
  group_by(pathogen, age_group) |>
  arrange(season, .by_group = TRUE) |>
  mutate(previous_season = lag(season),
         consecutive = as.integer(substr(season, 1, 4)) - as.integer(substr(previous_season, 1, 4)) == 1,
         peak_change_pp = if_else(consecutive & complete_eligible & lag(complete_eligible),
                                  peak_pct - lag(peak_pct), NA_real_)) |>
  ungroup() |>
  select(pathogen, age_group, season, previous_season, complete_eligible, peak_pct, peak_change_pp)
write_csv(peak_changes, "output/tables/08_SEASONAL_PEAK_CHANGES.csv")

# 09. SMALL-DENOMINATOR SENSITIVITY
sensitivity <- seasonal |>
  group_by(pathogen, age_group, season) |>
  summarise(primary_weeks = sum(!is.na(primary_pct)),
            sensitivity_weeks = sum(!is.na(positivity)),
            primary_mean_pct = if (primary_weeks > 0) mean(primary_pct, na.rm = TRUE) else NA_real_,
            sensitivity_mean_pct = if (sensitivity_weeks > 0) mean(positivity, na.rm = TRUE) else NA_real_,
            .groups = "drop") |>
  mutate(mean_difference_pp = sensitivity_mean_pct - primary_mean_pct)
write_csv(sensitivity, "output/tables/09_SEASONAL_SENSITIVITY.csv")

# 10. FIGURES (consistent age colors and no background grid)
plot_theme <- theme_bw(base_size = 13) + theme(panel.grid = element_blank(),
                                               plot.title = element_text(face = "bold"), legend.position = "bottom")
age_colors <- c("0-11 months" = "#D55E00", "12-59 months" = "#009E73", "5-17 years" = "#0072B2")

# Figure 08: seasonal heatmaps for all nine pathogens
p08 <- seasonal |> filter(age_group == "All") |>
  ggplot(aes(season_week, season, fill = primary_pct)) +
  geom_tile() + facet_wrap(~pathogen, ncol = 3) +
  scale_fill_viridis_c(na.value = "grey80", name = "Positivity (%)") +
  scale_x_continuous(breaks = c(1, 13, 26, 39, 53)) +
  labs(title = "Seasonal respiratory virus activity", x = "Season week (July-June)", y = "Season",
       caption = "Grey = missing or flagged; white = outside observed coverage.") + plot_theme
ggsave("output/figures/08_SEASONAL_HEATMAP.png", p08, width = 15, height = 10, dpi = 300)

# Figure 09: RSV curves by season, all ages (missing weeks remain NA)
p09 <- rsv |> filter(age_group == "All") |>
  ggplot(aes(season_week, primary_pct, colour = season, group = season)) +
  geom_line(linewidth = 0.7) +
  labs(title = "RSV seasonal curves: all ages", x = "Season week (July-June)", y = "Weekly positivity (%)", colour = "Season") + plot_theme
ggsave("output/figures/09_RSV_SEASONAL_CURVES.png", p09, width = 12, height = 7, dpi = 300)

# Figure 10: seasonal RSV peak by broad age group, complete eligible seasons only
p10 <- season_metrics |> filter(pathogen == "RSV", age_group != "All", complete_eligible) |>
  ggplot(aes(season, peak_pct, fill = age_group)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  scale_fill_manual(values = age_colors, name = "Age group") +
  labs(title = "RSV seasonal peak positivity by age", x = "Season", y = "Peak weekly positivity (%)",
       caption = "Only seasons with complete eligible weekly observations are shown.") + plot_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("output/figures/10_RSV_SEASONAL_PEAKS.png", p10, width = 12, height = 7, dpi = 300)

# Figure 11: raw RSV observations and trailing four-week average
p11 <- rsv |> filter(age_group == "All") |>
  ggplot(aes(week_date)) + geom_line(aes(y = primary_pct, colour = "Weekly"), linewidth = 0.4, alpha = 0.7) +
  geom_line(aes(y = moving_average_4wk, colour = "4-week average"), linewidth = 0.9) +
  scale_colour_manual(values = c("Weekly" = "grey50", "4-week average" = "#0072B2"), name = NULL) +
  labs(title = "RSV weekly and smoothed positivity", x = "Week ending", y = "Positivity (%)") + plot_theme
ggsave("output/figures/11_RSV_MOVING_AVERAGE.png", p11, width = 13, height = 6, dpi = 300)

# Figure 12: continuous RSV activity episodes at 5% threshold.
# Solid = fully observed; dashed = uncertain boundary. Multiple episodes
# can occur in a season, and episodes may span two seasons.
timing_plot <- rsv_timing |> filter(threshold == 5)
p12 <- ggplot(timing_plot, aes(y = age_group, x = observed_start,
                               xend = observed_end, yend = age_group,
                               colour = age_group, linetype = timing_status == "Estimable")) +
  geom_segment(linewidth = 2) +
  scale_colour_manual(values = c("All" = "#444444", age_colors), guide = "none") +
  scale_y_discrete(limits = rev(c("All", "0-11 months", "12-59 months", "5-17 years"))) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "dashed"),
                        breaks = c("FALSE", "TRUE"),
                        labels = c("Boundary uncertain", "Estimable"),
                        name = NULL) +
  labs(title = "RSV sustained activity episodes (exploratory 5% threshold)",
       x = "Week ending", y = "Age group",
       caption = "Dashed spans show observed activity only; full duration is unknown.") + plot_theme
if (nrow(timing_plot) > 0) {
  ggsave("output/figures/12_RSV_ACTIVITY_DURATION.png", p12,
         width = 13, height = 5, dpi = 300)
}

# 11. NEW: MULTIPATHOGEN SEASONAL COMPARISONS
# Compare only fully eligible seasons. No universal epidemic threshold.
p_all_peaks <- season_metrics |>
  filter(age_group != "All", complete_eligible) |>
  ggplot(aes(season, peak_pct, fill = age_group)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  facet_wrap(~ pathogen, ncol = 3) +
  scale_fill_manual(values = age_colors, name = "Age group") +
  labs(title = "Seasonal peak positivity across nine respiratory viruses",
       x = "Season", y = "Peak weekly positivity (%)",
       caption = "Only fully eligible age-pathogen-seasons shown; missing bars are not zero.") +
  plot_theme + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 8))
ggsave("output/figures/10A_ALL_PATHOGEN_SEASONAL_PEAKS.png", p_all_peaks, width = 17, height = 12, dpi = 300)

p_all_smooth <- seasonal |> filter(age_group == "All") |>
  ggplot(aes(week_date)) + geom_line(aes(y = primary_pct), colour = "grey65", linewidth = 0.4) +
  geom_line(aes(y = moving_average_4wk), colour = "#0072B2", linewidth = 0.7) +
  facet_wrap(~ pathogen, ncol = 3) +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  labs(title = "Weekly and four-week average respiratory virus positivity",
       x = NULL, y = "Positivity (%)", caption = "Blue = trailing four-week average; grey = weekly observations.") + plot_theme
ggsave("output/figures/11A_ALL_PATHOGEN_MOVING_AVERAGES.png", p_all_smooth, width = 16, height = 11, dpi = 300)

# 12. FINAL QC AND CONSOLE OUTPUT
seasonality_qc <- season_metrics |>
  group_by(pathogen, age_group) |>
  summarise(seasons = n(), complete_calendar_seasons = sum(complete_calendar),
            complete_eligible_seasons = sum(complete_eligible), .groups = "drop")
write_csv(seasonality_qc, "output/qc/23_NVSN_SEASONALITY_QC.csv")
print(seasonality_qc, n = Inf)
print(season_metrics |> filter(pathogen == "RSV", age_group == "All"), n = Inf, width = Inf)
print(rsv_timing |> filter(threshold == 5), n = Inf, width = Inf)
print(count(rsv_timing, threshold, timing_status), n = Inf)
# END. No hypothesis testing, no causal or vaccine effectiveness claims.

