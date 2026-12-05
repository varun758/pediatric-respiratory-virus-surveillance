# Script 16 | Public NVSN surveillance dashboard | v1.0
# Presentation only: no API calls, clinical data, or model fitting.
# Shiny has two parts: UI describes layout; server computes outputs.
library(shiny)
library(dplyr)
library(readr)
library(ggplot2)
library(DT)

# 01. Locate repository independently of the working directory.
root <- Sys.getenv('NVSN_REPO_ROOT', unset = '')
if (!nzchar(root)) root <- if (dir.exists('data/processed')) '.' else '..'
root <- normalizePath(root, mustWork = TRUE)
mon <- file.path(root, 'output/surveillance_monitoring')
comp <- file.path(root, 'output/comparative_validation')
hist_path <- file.path(root, 'data/processed/NVSN_HISTORICAL_COMPLETE.csv')
read_saved <- function(dir, name) {
  path <- file.path(dir, name)
  if (!file.exists(path)) stop('Missing input: ', path)
  read_csv(path, show_col_types = FALSE)
}
# Fingerprints prevent accidental mixing of refreshed data and old analyses.
fp <- read_saved(mon, '00_INPUT_FINGERPRINT.csv')
stopifnot(nrow(fp) == 3L, all(file.exists(file.path(root, fp$file))),
          identical(as.character(fp$md5), unname(tools::md5sum(file.path(root, fp$file)))))
hash <- unname(tools::md5sum(hist_path))
matched <- function(dir) {
  path <- file.path(dir, '00_INPUT_FINGERPRINT.csv')
  if (!file.exists(path)) return(FALSE)
  x <- read_saved(dir, '00_INPUT_FINGERPRINT.csv')
  nrow(x) == 1L && isTRUE(x$md5 == hash)
}
settings <- read_saved(mon, '01_SETTINGS.csv')
stale_days <- as.numeric(settings$value[match('stale_days', settings$setting)])
stopifnot(length(stale_days) == 1L, is.finite(stale_days), stale_days >= 0)
latest <- read_saved(mon, '05_LATEST_MONITORING.csv') |> mutate(week_date = as.Date(week_date))
stopifnot(nrow(latest)==36L, !anyNA(latest$week_date), length(unique(latest$week_date))==1L,
          !anyDuplicated(latest[c('pathogen','age_group')]))
snapshot <- unique(latest$week_date)
stopifnot(snapshot <= Sys.Date())
recent <- read_saved(mon, '04_MONITORING_HISTORY.csv') |> mutate(week_date=as.Date(week_date))
alerts <- read_saved(mon, '06_EXPLORATORY_FLAGS.csv')
enroll <- read_saved(mon, '07_ENROLLMENT_MONITORING.csv') |> mutate(week_date=as.Date(week_date))
qc <- read_saved(mon, '12_QC_SUMMARY.csv')
source_qc <- read_saved(mon, '03_SOURCE_COMPARISON.csv')
hist <- read_csv(hist_path, show_col_types=FALSE) |> mutate(week_date=as.Date(week_date),
  eligible_pct=if_else(!is.na(small_denominator) & !small_denominator, positivity, NA_real_))
ages <- c('All','0-11 months','12-59 months','5-17 years')
pathogens <- sort(unique(latest$pathogen))
comparison_ok <- matched(comp)
optional_csv <- function(dir, name) {
  if (!matched(dir) || !file.exists(file.path(dir,name))) return(NULL)
  read_saved(dir,name)
}
metrics <- optional_csv(comp,'05_METRICS_COMMON.csv')
registry <- optional_csv(comp,'17_MODEL_REGISTRY.csv')
paired <- optional_csv(comp,'13_PAIRED_STRATEGY_COMPARISON.csv')
intervals <- optional_csv(comp,'16_INTERVAL_METRICS.csv')
incremental <- optional_csv(comp,'15_INCREMENTAL_MULTIPATHOGEN.csv')
forecast <- read_saved(mon,'08_FORECAST_MONITORING.csv')
forecast_ok <- comparison_ok && nrow(forecast)>0L && all(!is.na(forecast$origin)) && all(as.Date(forecast$origin)==snapshot)
if (forecast_ok) forecast <- forecast |> mutate(origin=as.Date(origin),target_date=as.Date(target_date))
# Archived figures are shown only with matching historical fingerprints.
archives <- data.frame(label=c('GAM refinement','Interrupted time series','Age interactions','Multipathogen associations','Change points'),
 dir=c('gam_refinement','interrupted_time_series','age_interaction_v1_1','multipathogen','changepoint'),
 file=c('06A_01_MEAN_STRUCTURE_COMPARISON.png','07_02_ITS_CONTRASTS.png','08_03_PAIRWISE_HEATMAP.png','09_03_ADJUSTED_CORRELATIONS.png','10_04_SENSITIVITY.png'))
report_file <- file.path(root,'output/reporting/NVSN_SURVEILLANCE_REPORT.html')

# 02. UI: native Shiny navigation and lightweight CSS (no external assets).
css <- 'body{background:#f4f7fa;color:#183247} .navbar{background:#12354b!important} .navbar a{color:white!important} .navbar .active a{background:#276078!important} .well{background:white;border:1px solid #d9e3ea} .metric{background:white;border:1px solid #d9e3ea;border-radius:8px;padding:16px;margin-bottom:14px;min-height:105px} .metric strong{font-size:29px;display:block;color:#12354b} .metric small{color:#526879} .notice{padding:12px;border-left:4px solid #b66a12;background:#fff4df;margin:12px 0} .paneltext{background:white;padding:16px;border-radius:8px;margin:12px 0} h2,h3{font-weight:600} .dataTables_wrapper{background:white;padding:10px;overflow-x:auto}'
metric <- function(label,value) div(class='metric',tags$small(label),strong(value))
ui <- navbarPage('NVSN | Pediatric surveillance', id='nav',
  header=tagList(tags$head(tags$style(HTML(css))),uiOutput('freshness'),
    p('Independent public-data research portfolio | Not an official CDC product or clinical alert system.')),
  tabPanel('Overview', fluidRow(column(3,uiOutput('kpi1')),column(3,uiOutput('kpi2')),column(3,uiOutput('kpi3')),column(3,uiOutput('kpi4'))),
    fluidRow(column(7,plotOutput('overview_plot',height=380)),column(5,h3('Activity flags'),DTOutput('flag_table'))),
    h3('Latest overall positivity'),DTOutput('overall_table')),
  tabPanel('Historical trends',sidebarLayout(sidebarPanel(selectInput('hist_p','Pathogen',pathogens,selected='RSV'),selectInput('hist_a','Age group',ages),dateRangeInput('hist_dates','Date range',start=min(hist$week_date),end=max(hist$week_date),min=min(hist$week_date),max=max(hist$week_date)),downloadButton('hist_download','Download filtered CSV')),mainPanel(plotOutput('hist_plot',height=420),p('Flagged or missing weeks are gaps; not zero positivity.'),DTOutput('hist_table')))),
  tabPanel('Seasonality',sidebarLayout(sidebarPanel(selectInput('season_p','Pathogen',pathogens,selected='RSV'),selectInput('season_a','Age group',ages)),mainPanel(plotOutput('season_plot',height=460),p('July–June season week; partial seasons may appear. Weekly positivity is not weighted by testing denominators.')))),
  tabPanel('Monitoring',sidebarLayout(sidebarPanel(selectInput('mon_p','Pathogen',pathogens,selected='RSV'),selectInput('mon_a','Age group',ages),downloadButton('mon_download','Download monitoring CSV')),mainPanel(plotOutput('mon_plot',height=360),DTOutput('mon_table'),h3('All activity classifications'),plotOutput('heat',height=420)))),
  tabPanel('Statistical modeling',selectInput('archive','Archived analysis',choices=setNames(archives$dir,archives$label)),uiOutput('archive_note'),imageOutput('archive_image',height='auto'),p('Historical model results are exploratory, not causal estimates.')),
  tabPanel('Forecasts',selectInput('fc_p','Pathogen',pathogens,selected='RSV'),uiOutput('fc_note'),plotOutput('fc_plot',height=380),DTOutput('fc_table'),p('Separate horizon models; points are not a continuous forecast path. Missing intervals are not invented.')),
  tabPanel('Model performance',fluidRow(column(4,selectInput('perf_p','Pathogen',pathogens,selected='RSV')),column(4,selectInput('perf_h','Horizon (weeks)',c(1,2,4,8),selected=2))),plotOutput('perf_plot',height=400),DTOutput('perf_table'),h3('Locked model registry'),DTOutput('registry_table'),h3('Matched statistical versus ML comparison'),DTOutput('paired_table'),h3('Multipathogen feature comparison'),DTOutput('incremental_table'),h3('Prediction interval diagnostics'),DTOutput('interval_table')),
  tabPanel('Enrollment',plotOutput('enroll_plot',height=400),p('Enrollment is not the pathogen testing denominator.'),DTOutput('enroll_table')),
  tabPanel('Reports & QC',h3('Saved Quarto report'),p('The downloaded report retains its original render date; regenerate with Script 15 for updated results.'),downloadButton('report_download','Download saved HTML'),h3('Monitoring QC'),DTOutput('qc_table'),h3('Source comparison'),DTOutput('source_table'),h3('Input fingerprints'),DTOutput('fp_table')),
  tabPanel('About',div(class='paneltext',h2('Methods and limitations'),p('Public CDC NVSN surveillance; nine pathogens and four overlapping age classifications.'),p('Empirical seasonal percentiles, robust median absolute deviation, nonoverlapping four-week trend comparisons and two consecutive eligible weeks above P90 define exploratory flags.'),p('Positivity is not incidence or severity. No patient-level associations, coinfections, causal effects or vaccine effectiveness can be inferred.'),p('Forecasts use a frozen snapshot, development-selected models and small retrospective evaluation samples. Prospective validation is required.'),tags$a(href='https://data.cdc.gov/d/r229-z6ma',target='_blank','CDC weekly dataset'),br(),tags$a(href='https://data.cdc.gov/d/kipu-qxy8',target='_blank','CDC historical dataset'),p('Restart the app after updating upstream outputs.'))))

# 03. Server: reactive expressions recompute only when their inputs change.
server <- function(input, output, session) {
  # Refresh displayed age each minute; no automatic data download.
  today <- reactive({invalidateLater(60000,session); Sys.Date()})
  stale <- reactive(as.integer(today()-snapshot)>stale_days)
  output$freshness <- renderUI(div(class='notice',strong(if(stale()) 'Historical snapshot — stale data' else 'Snapshot within configured reporting lag'),br(),paste('Week ending',snapshot,'| Data age:',as.integer(today()-snapshot),'days | Threshold:',stale_days,'days. Not live surveillance.')))
  output$kpi1 <- renderUI(metric('Pathogens',length(pathogens)))
  output$kpi2 <- renderUI(metric('Eligible series',sum(latest$eligible %in% TRUE)))
  output$kpi3 <- renderUI(metric('Exploratory flags',nrow(alerts)))
  output$kpi4 <- renderUI(metric('Latest enrollment',format(tail(enroll$enrollment,1),big.mark=',')))
  theme_app <- theme_minimal(base_size=13)+theme(panel.grid.minor=element_blank(),legend.position='bottom')
  # DT supplies search, sorting and pagination; escape text by default.
  table_view <- function(x) {validate(need(!is.null(x),'Unavailable: output missing or snapshot mismatch.')); datatable(x,rownames=FALSE,escape=TRUE,options=list(pageLength=10,scrollX=TRUE))}
  output$overview_plot <- renderPlot(ggplot(filter(latest,age_group=='All'),aes(reorder(pathogen,observed),observed))+geom_col(fill='#0072B2')+geom_point(aes(y=reference_p90),colour='#D55E00',size=3)+coord_flip()+labs(x=NULL,y='Positivity (%)',title='Latest overall positivity',subtitle='Orange marker: historical 90th percentile')+theme_app)
  output$flag_table <- renderDT(table_view(alerts |> select(pathogen,age_group,monitoring_flag) |> mutate(scope=if(stale()) 'Historical snapshot only' else 'Exploratory snapshot flag')))
  output$overall_table <- renderDT(table_view(filter(latest,age_group=='All') |> select(pathogen,observed,change_1w_pp,reference_p90,activity,trend,monitoring_flag)))
  hist_filtered <- reactive({req(input$hist_p,input$hist_a,input$hist_dates); filter(hist,pathogen==input$hist_p,age_group==input$hist_a,week_date>=input$hist_dates[1],week_date<=input$hist_dates[2]) |> arrange(week_date)})
  output$hist_plot <- renderPlot({d<-hist_filtered();validate(need(nrow(d)>0,'No observations in date range.'));ggplot(d,aes(week_date,eligible_pct))+geom_line(colour='#0072B2')+labs(x=NULL,y='Positivity (%)')+theme_app})
  output$hist_table <- renderDT(table_view(hist_filtered() |> select(week_date,pathogen,age_group,positivity,small_denominator,eligible_pct)))
  output$hist_download <- downloadHandler(filename=function() 'NVSN_filtered_history.csv',content=function(file) write_csv(hist_filtered(),file))
  # Calculate July–June season week from calendar dates; no model fitting.
  output$season_plot <- renderPlot({d<-filter(hist,pathogen==input$season_p,age_group==input$season_a) |> mutate(syear=as.integer(format(week_date,'%Y'))-as.integer(format(week_date,'%m')<'07'),season_label=paste0(syear,'–',syear+1L),season_week=as.integer((week_date-as.Date(paste0(syear,'-07-01')))/7)+1L);ggplot(d,aes(season_week,eligible_pct,colour=season_label,group=season_label))+geom_line()+labs(x='Week within July–June season',y='Positivity (%)',colour='Season')+theme_app})
  mon_filtered <- reactive(filter(recent,pathogen==input$mon_p,age_group==input$mon_a) |> arrange(week_date))
  output$mon_plot <- renderPlot(ggplot(mon_filtered(),aes(week_date))+geom_ribbon(aes(ymin=reference_p10,ymax=reference_p90),fill='#B9D7E8')+geom_line(aes(y=reference_median),linetype=2)+geom_line(aes(y=observed),colour='#0072B2',linewidth=.8)+labs(x=NULL,y='Positivity (%)',subtitle='Band: historical P10–P90; dashed: median')+theme_app)
  output$mon_table <- renderDT(table_view(mon_filtered() |> select(week_date,observed,reference_p90,activity,trend,monitoring_flag)))
  output$mon_download <- downloadHandler(filename=function() 'NVSN_monitoring.csv',content=function(file) write_csv(mon_filtered(),file))
  output$heat <- renderPlot(ggplot(latest,aes(factor(age_group,levels=ages),pathogen,fill=activity))+geom_tile(colour='white')+scale_fill_manual(values=c('Very elevated'='#A63603','Elevated'='#E6550D','Above typical'='#FDAE6B','Typical'='#D9E5EC','Below typical'='#6BAED6','Unavailable'='#BDBDBD','Insufficient reference'='#F0F0F0'))+labs(x=NULL,y=NULL)+theme_app)
  archive_path <- reactive({req(input$archive); a<-archives[archives$dir==input$archive,,drop=FALSE]; dir<-file.path(root,'output',a$dir); p<-file.path(dir,a$file); if(matched(dir)&&file.exists(p)) p else NULL})
  output$archive_note <- renderUI(if(is.null(archive_path())) p('Archived figure unavailable or historical fingerprint does not match.'))
  output$archive_image <- renderImage({p<-archive_path();validate(need(!is.null(p),'No matching figure.'));list(src=p,contentType='image/png',width='100%',alt='Archived statistical analysis figure')},deleteFile=FALSE)
  fc_filtered <- reactive({validate(need(forecast_ok,'No matching forecast snapshot.'));filter(forecast,pathogen==input$fc_p) |> mutate(target_status=case_when(target_date<today()~'Elapsed target; outcome not in snapshot',target_date==today()~'Target today',TRUE~'Future target as of today'))})
  
output$fc_note <- renderUI(
    p(
      if (!forecast_ok) {
        "Forecasts withheld: missing or unmatched snapshot."
      } else if (stale()) {
        "Historical forecasts from a stale origin; not current predictions."
      } else {
        "Provisional forecasts from matched snapshot."
      }
    )
  )
  
output$fc_plot <- renderPlot({
    
    ggplot(fc_filtered(), aes(target_date, prediction)) +
      
      geom_line(
        aes(group = 1),
        colour = "#0072B2",
        linewidth = 1,
        linetype = "dashed"
      ) +
      
      geom_point(
        colour = "#0072B2",
        size = 3
      ) +
      
      geom_errorbar(
        aes(ymin = lower95, ymax = upper95),
        width = 2,
        na.rm = TRUE
      ) +
      
      labs(
        x = NULL,
        y = "Predicted positivity (%)",
        title = paste("Origin:", snapshot),
        subtitle = "95% intervals where available",
        caption = "Dashed line connects separately generated forecasts."
      ) +
      
      theme_app
  })
  
  output$fc_table <- renderDT(table_view(fc_filtered() |> select(origin,target_date,horizon,model_id,prediction,lower95,upper95,target_status)))
  perf_filtered <- reactive({validate(need(!is.null(metrics),'No matching comparison metrics.'));filter(metrics,pathogen==input$perf_p,horizon==as.numeric(input$perf_h),split=='Retrospective2026')})
  output$perf_plot <- renderPlot(ggplot(perf_filtered(),aes(reorder(model_id,mae_pp),mae_pp))+geom_col(fill='#0072B2')+coord_flip()+labs(x=NULL,y='MAE (percentage points)',subtitle='Retrospective ranking; not model selection')+theme_app)
  output$perf_table <- renderDT(table_view(perf_filtered()))
  output$registry_table <- renderDT(table_view(registry))
  output$paired_table <- renderDT({validate(need(!is.null(paired),'No matched comparison.'));table_view(select(paired,-any_of(c('ml_wins','ties'))))}) # Script 14 corrected counts separately.
  output$incremental_table <- renderDT(table_view(incremental))
  output$interval_table <- renderDT(table_view(intervals))
  output$enroll_plot <- renderPlot(ggplot(enroll,aes(week_date))+geom_line(aes(y=enrollment),colour='#0072B2')+geom_line(aes(y=prior_mean8),colour='#D55E00',linetype=2)+labs(x=NULL,y='Weekly enrollment',subtitle='Dashed: previous eight-week mean')+theme_app)
  output$enroll_table <- renderDT(table_view(arrange(enroll,desc(week_date))))
  output$qc_table <- renderDT(table_view(qc)); output$source_table <- renderDT(table_view(source_qc)); output$fp_table <- renderDT(table_view(fp))
  output$report_download <- downloadHandler(filename=function() basename(report_file),content=function(file) {if(!file.exists(report_file)) stop('Run Script 15 first.');stopifnot(file.copy(report_file,file,overwrite=TRUE))},contentType='text/html')
}
shinyApp(ui, server)
