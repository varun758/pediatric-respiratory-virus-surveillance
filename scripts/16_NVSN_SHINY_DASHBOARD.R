# Run from repository root. Install missing packages once, then launch.
required <- c('shiny','dplyr','readr','ggplot2','DT')
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install missing packages: ',paste(missing,collapse=', '))
root <- normalizePath('.',mustWork=TRUE)
stopifnot(file.exists(file.path(root,'app','app.R')),
          file.exists(file.path(root,'output','surveillance_monitoring','05_LATEST_MONITORING.csv')))
# Use an environment variable so Shiny can find repository inputs even
# when its working directory is app/. Restore it after stopping the app.
launch_dashboard <- function() {
  old <- Sys.getenv('NVSN_REPO_ROOT',unset=NA_character_)
  on.exit(if(is.na(old)) Sys.unsetenv('NVSN_REPO_ROOT') else Sys.setenv(NVSN_REPO_ROOT=old))
  Sys.setenv(NVSN_REPO_ROOT=root)
  shiny::runApp(file.path(root,'app'),host='127.0.0.1',launch.browser=TRUE)
}
launch_dashboard()
