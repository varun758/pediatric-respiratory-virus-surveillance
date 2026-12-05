# 15_NVSN_AUTOMATED_REPORTING.R | v1.1
# Run from repository root. Reporting only: no API calls or model fitting.
# Quarto is a separate command-line application, not just an R package.
# The companion template contains the statistical explanations and graphics.

# 01. Environment and dependencies --------------------------------------
required <- c('readr','dplyr','ggplot2','knitr','rmarkdown','tibble')
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install missing R packages: ',paste(missing,collapse=', '))
quarto <- Sys.which('quarto')
# RStudio sometimes bundles Quarto without placing it on PATH.
if(!nzchar(quarto) && nzchar(Sys.getenv('RSTUDIO_QUARTO'))) {
  candidate <- Sys.getenv('RSTUDIO_QUARTO')
  if(dir.exists(candidate)) candidate <- file.path(candidate,'quarto')
  if(file.exists(candidate)) quarto <- candidate
}
if(!nzchar(quarto)) stop('Quarto CLI not found. Install Quarto or add it to PATH; see https://quarto.org/docs/get-started/')
root <- normalizePath('.',mustWork=TRUE)
template <- file.path(root,'reports','NVSN_SURVEILLANCE_REPORT.qmd')
# One-time setup: look for the template in the repository or Mac Downloads.
# No file.choose() prompts: safe for unattended GitHub Actions execution.
if (!file.exists(template)) {
  dir.create(dirname(template), recursive=TRUE, showWarnings=FALSE)
  candidates <- c(file.path(root, 'NVSN_SURVEILLANCE_REPORT.qmd'),
                  file.path(root, 'scripts', 'NVSN_SURVEILLANCE_REPORT.qmd'),
                  path.expand('~/Downloads/NVSN_SURVEILLANCE_REPORT.qmd'))
  # Only search personal Downloads during an interactive session.
  if (!interactive()) candidates <- candidates[1:2]
  found <- candidates[file.exists(candidates)]
  if (length(found)) {
    stopifnot(file.copy(found[1], template, overwrite=FALSE))
    message('Template copied from: ', found[1])
  } else {
    stop('Missing Quarto template. Copy NVSN_SURVEILLANCE_REPORT.qmd to: ', template,
         '\nWorking directory: ', root)
  }
}
message('Using template: ', template)
monitor <- file.path(root,'output','surveillance_monitoring')
required_files <- c('00_INPUT_FINGERPRINT.csv','01_SETTINGS.csv','02_DATA_FRESHNESS.csv',
                    '03_SOURCE_COMPARISON.csv','04_MONITORING_HISTORY.csv','05_LATEST_MONITORING.csv',
                    '06_EXPLORATORY_FLAGS.csv','07_ENROLLMENT_MONITORING.csv','08_FORECAST_MONITORING.csv',
                    '09_FORECAST_STATUS.csv','12_QC_SUMMARY.csv')
if(!all(file.exists(file.path(monitor,required_files)))) stop('Missing Script 14 outputs: ',paste(required_files[!file.exists(file.path(monitor,required_files))],collapse=', '))

# 02. Verify provenance before creating a report -------------------------
# A fingerprint is a checksum of file bytes. It does not prove scientific
# validity, but detects a changed input snapshot. Never mix snapshots silently.
fp <- readr::read_csv(file.path(monitor,'00_INPUT_FINGERPRINT.csv'),show_col_types=FALSE)
stopifnot(all(c('file','md5') %in% names(fp)),nrow(fp)==3L,
          all(file.exists(file.path(root,fp$file))),
          identical(as.character(fp$md5),unname(tools::md5sum(file.path(root,fp$file)))))
report_dir <- file.path(root,'output','reporting')
dir.create(report_dir,recursive=TRUE,showWarnings=FALSE)

# 03. Render in an isolated temporary directory --------------------------
# A failed render must not overwrite a previously successful report.
# The template receives the repository root explicitly via an environment
# variable, so it can find data even though Quarto runs in another directory.
render_report <- function() {
  stage <- tempfile('nvsn_report_'); dir.create(stage)
  previous <- getwd()
  on.exit({setwd(previous); unlink(stage,recursive=TRUE)},add=TRUE)
  old <- Sys.getenv('NVSN_REPO_ROOT',unset=NA_character_)
  on.exit(if(is.na(old)) Sys.unsetenv('NVSN_REPO_ROOT') else Sys.setenv(NVSN_REPO_ROOT=old),add=TRUE)
  Sys.setenv(NVSN_REPO_ROOT=root)
  stopifnot(file.copy(template,file.path(stage,'NVSN_SURVEILLANCE_REPORT.qmd')))
  setwd(stage)
  log <- file.path(report_dir,'15_RENDER_LOG.txt')
  message('Rendering HTML report. Log: ', log)
  status <- system2(quarto,c('render','NVSN_SURVEILLANCE_REPORT.qmd','--to','html'),stdout=log,stderr=log)
  built <- file.path(stage,'NVSN_SURVEILLANCE_REPORT.html')
  if(!identical(as.integer(status),0L) || !file.exists(built) || file.info(built)$size<=0) {
    if (file.exists(log)) cat(paste(tail(readLines(log, warn=FALSE), 30), collapse='\n'), '\n')
    stop('Quarto render failed. See ',log)
  }
  # embed-resources in YAML produces a portable HTML file.
  target <- file.path(report_dir,'NVSN_SURVEILLANCE_REPORT.html')
  stopifnot(file.copy(built,target,overwrite=TRUE))
  manifest <- data.frame(render_date=as.character(Sys.Date()),report=basename(target),
                         html_bytes=file.info(target)$size,html_md5=unname(tools::md5sum(target)),
                         historical_md5=fp$md5[grepl('NVSN_HISTORICAL_COMPLETE.csv$',fp$file)],
                         template_md5=unname(tools::md5sum(template)))
  readr::write_csv(manifest,file.path(report_dir,'15_REPORT_MANIFEST.csv'))
  return(target)
}
report_path <- render_report()
report_qc <- tibble::tibble(check=c('HTML exists','HTML nonempty','Monitoring input fingerprints match'),
                            passed=c(file.exists(report_path),file.info(report_path)$size>0,TRUE))
readr::write_csv(report_qc,file.path(report_dir,'15_REPORT_QC.csv'))
print(report_qc)
message('Report created: ',report_path)
# 04. Display and open the completed report -----------------------------
cat('\nSCRIPT 15 COMPLETED SUCCESSFULLY\n')
cat('Report location: ', report_path, '\n', sep='')
cat('Report size (MB): ', round(file.info(report_path)$size / 1024^2, 2), '\n', sep='')
# Open only in an interactive session; do not launch a browser in CI.
if (interactive() && file.exists(report_path)) {
  tryCatch({
    if (identical(Sys.info()[['sysname']], 'Darwin')) {
      open_status <- system2('open', shQuote(report_path))
      if (!identical(as.integer(open_status), 0L)) browseURL(report_path)
    } else {
      browseURL(report_path)
    }
  }, error=function(e) message('Report saved; open manually: ', report_path,
                               '\nBrowser message: ', conditionMessage(e)))
}
# To open later: browseURL(report_path)

