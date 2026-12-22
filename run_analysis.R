# Run from repository root: Rscript run_analysis.R kerman|idf|all|demo
args <- commandArgs(trailingOnly=TRUE)
mode <- if(length(args)) args[1] else 'all'
if(!mode %in% c('kerman','idf','all','demo')) stop('Usage: Rscript run_analysis.R kerman|idf|all|demo')
source('config/settings.R');source('R/common.R');source('R/Persian_Paper.R');source('R/NHaz.R')
packages <- if(mode=='kerman') 'nortest' else if(mode=='idf') 'extRemes' else c('nortest','extRemes')
for(p in packages) if(!requireNamespace(p,quietly=TRUE)) stop('Install packages first: Rscript scripts/install_packages.R')
if(mode=='demo') {
  # Two cities, full study periods and all specified models, entirely synthetic.
  STATIONS <- c('Kerman','Zahedan')
  source('scripts/generate_demo_data.R');generate_demo_data('data/demo',STATIONS)
}
input <- if(mode=='demo') 'data/demo' else 'data/raw'
output <- if(mode=='demo') 'outputs/demo' else 'outputs/research'
dir.create(output,recursive=TRUE,showWarnings=FALSE)
writeLines(c(paste('Mode:',mode),paste('Input:',input),paste('Run time:',Sys.time()),capture.output(sessionInfo()),capture.output(dput(list(HIST=HIST,FUT=FUT,SSP=SSP,STATIONS=STATIONS,KERMAN_MODELS=KERMAN_MODELS,KERMAN_SELECTION_SCALE=KERMAN_SELECTION_SCALE,IDF_MODELS=IDF_MODELS,DURATIONS=DURATIONS,RETURN_PERIODS=RETURN_PERIODS,ALPHA=ALPHA,SEASON_LABELS=SEASON_LABELS,IDF_TREND_METHOD=IDF_TREND_METHOD,IDF_REFERENCE=IDF_REFERENCE,KERMAN_BASELINE=KERMAN_BASELINE)))),file.path(output,'run_info.txt'))
if(mode %in% c('kerman','all','demo')) run_kerman(file.path(input,'kerman_daily.csv'),file.path(output,'kerman'))
if(mode %in% c('idf','all','demo')) run_idf(file.path(input,'idf_daily.csv'),file.path(output,'idf'))

if(mode=='demo') {
  failures <- read.csv(file.path(output,'idf','fit_failures.csv'))
  if(nrow(failures)>0) stop('Demo GEV fits failed; inspect outputs/demo/idf/fit_failures.csv.')
}
