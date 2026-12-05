# ============================================================
# PROJECT: Pediatric Respiratory Virus Surveillance
# SCRIPT:  01_NVSN_API_DATA_EXTRACTION.R
# VERSION: 4.0
# PURPOSE: Download two public CDC NVSN ARI datasets
# ============================================================

# Run from the root of your LOCAL personal GitHub repository.
# Original data are preserved as character values for later QC.
# Run individual dataset sections to troubleshoot or refresh data.

# 01. PACKAGES ------------------------------------------------
# Install once, if needed:
# install.packages(c("httr2", "jsonlite", "dplyr", "readr"))

library(httr2)
library(jsonlite)
library(dplyr)
library(readr)

# 02. OUTPUT FOLDERS ------------------------------------------

getwd()
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("output/qc", recursive = TRUE, showWarnings = FALSE)

# 03. SIMPLE API FUNCTION -------------------------------------
# The API returns a maximum number of rows per request.
# This single loop retrieves additional pages until finished.
# :id provides a stable ordering for pagination.
# A source count is checked before and after extraction.
# If counts disagree, stop BEFORE replacing an existing CSV.

get_cdc_data <- function(dataset_id) {
  
  url <- paste0("https://data.cdc.gov/resource/", dataset_id, ".json")
  page_size <- 10000
  offset <- 0
  pages <- list()
  
  # Count rows at the source before downloading.
  count_request <- request(url) |>
    req_url_query(`$select` = "count(*) AS total") |>
    req_retry(max_tries = 3) |>
    req_timeout(120)
  
  count_response <- req_perform(count_request)
  expected <- as.numeric(resp_body_json(count_response)[[1]]$total)
  
  if (length(expected) != 1 || !is.finite(expected) || expected <= 0) {
    stop("Source count unavailable or zero: ", dataset_id)
  }
  
  repeat {
    response <- request(url) |>
      req_url_query(
        `$limit` = page_size,
        `$offset` = offset,
        `$order` = ":id"
      ) |>
      req_retry(max_tries = 3) |>
      req_timeout(120) |>
      req_perform()
    
    page <- fromJSON(resp_body_string(response))
    
    if (length(page) == 0) break
    
    page <- as.data.frame(page)
    pages[[length(pages) + 1]] <- page
    
    cat(dataset_id, "| Offset:", offset,
        "| Rows:", nrow(page), "\n")
    
    if (nrow(page) < page_size) break
    
    offset <- offset + nrow(page)
  }
  
  result <- bind_rows(pages)
  
  # Check source count again to detect changes during pagination.
  final_count <- as.numeric(
    resp_body_json(req_perform(count_request))[[1]]$total
  )
  
  if (!isTRUE(expected == final_count && nrow(result) == expected)) {
    stop("Row count mismatch for ", dataset_id,
         ": before = ", expected,
         ", downloaded = ", nrow(result),
         ", after = ", final_count)
  }
  
  cat("Verified row count:", nrow(result), "\n\n")
  return(result)
}

# 04. CHOOSE DATA MODE
# FALSE uses your existing research snapshot; no network calls.
# TRUE downloads a NEW dated snapshot only; never replaces research files.
refresh_api <- FALSE
weekly_path <- "data/raw/06_NVSN_WEEKLY_PATHOGEN_DETECTIONS.csv"
historical_path <- "data/raw/07_NVSN_HISTORICAL_POSITIVITY.csv"

if (refresh_api) {
  snapshot_dir <- file.path("data/snapshots", format(Sys.time(), "%Y%m%d_%H%M%S", tz = "UTC"))
  stopifnot(!dir.exists(snapshot_dir))
  nvsn_weekly_new <- get_cdc_data("r229-z6ma")
  nvsn_historical_new <- get_cdc_data("kipu-qxy8")
  dir.create(snapshot_dir, recursive = TRUE)
  write_csv(nvsn_weekly_new, file.path(snapshot_dir, basename(weekly_path)))
  write_csv(nvsn_historical_new, file.path(snapshot_dir, basename(historical_path)))
  cat("New snapshot saved:", snapshot_dir, "\n")
}

# 05. READ EXISTING RESEARCH FILES
# First-time users may copy a reviewed snapshot into data/raw manually.
stopifnot(file.exists(weekly_path), file.exists(historical_path))
nvsn_weekly <- read_csv(weekly_path, col_types = cols(.default = col_character()))
nvsn_historical <- read_csv(historical_path, col_types = cols(.default = col_character()))

# 06. INVENTORY AND FILE FINGERPRINTS
qc_summary <- tibble(
  dataset = c("NVSN_WEEKLY", "NVSN_HISTORICAL"),
  dataset_id = c("r229-z6ma", "kipu-qxy8"),
  rows = c(nrow(nvsn_weekly), nrow(nvsn_historical)),
  columns = c(ncol(nvsn_weekly), ncol(nvsn_historical)),
  exact_duplicates = c(sum(duplicated(nvsn_weekly)), sum(duplicated(nvsn_historical))),
  file_md5 = unname(tools::md5sum(c(weekly_path, historical_path))),
  qc_date = Sys.Date()
)
print(qc_summary)
write_csv(qc_summary, "output/qc/01_API_EXTRACTION_SUMMARY.csv")
# Research files are unchanged. QC date is not the extraction date.

