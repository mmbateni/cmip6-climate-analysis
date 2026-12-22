# Synthetic demonstration only. Never use these values as published results.
generate_demo_data <- function(out='data/demo',stations=c('Kerman','Zahedan')) {
  set.seed(202403);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  make <- function(st,m,s,temperature) {
    yrs <- if(s=='historical') HIST else FUT
    date <- seq(as.Date(sprintf('%d-01-01',min(yrs))),as.Date(sprintf('%d-12-31',max(yrs))),by='day')
    n <- length(date); day <- as.integer(format(date,'%j')); year <- as.integer(format(date,'%Y'))
    winter <- (1+cos(2*pi*(day-20)/365.25))/2
    ix <- if(s=='historical') 0 else match(s,SSP)
    model_scale <- if(m=='OBS') 1 else .65+sum(utf8ToInt(m))%%40/100
    pr <- rbinom(n,1,.04+.17*winter)*rgamma(n,shape=.8,scale=2.8*model_scale*(1+.06*ix))
    if(st=='Zahedan') pr <- pr*.65
    d <- data.frame(station=st,model=m,scenario=s,date=date,pr_mm=round(pr,4))
    if(temperature) d$tas_c <- round(16-12*cos(2*pi*(day-20)/365.25)+rnorm(n,0,2)+.025*(year-min(yrs))+ix*1.2+if(m=='OBS') 0 else model_scale-1,3)
    d
  }
  k <- list(make('Kerman','OBS','historical',TRUE))
  for(m in KERMAN_MODELS) for(s in c('historical',SSP)) k[[length(k)+1L]] <- make('Kerman',m,s,TRUE)
  write.csv(do.call(rbind,k),file.path(out,'kerman_daily.csv'),row.names=FALSE)
  idf <- list()
  for(st in stations) {
    idf[[length(idf)+1L]] <- make(st,'OBS','historical',FALSE)
    for(m in IDF_MODELS) for(s in c('historical',SSP[1:3])) idf[[length(idf)+1L]] <- make(st,m,s,FALSE)
  }
  write.csv(do.call(rbind,idf),file.path(out,'idf_daily.csv'),row.names=FALSE)
  writeLines('SYNTHETIC DATA. Not observations, CMIP6 outputs, or article results.',file.path(out,'SYNTHETIC.txt'))
}
