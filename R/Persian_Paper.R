# Paper 1: monthly linear scaling, model assessment, annual/seasonal analysis.
fit_scaling <- function(obs, hist) {
  o <- aggregate(cbind(pr_mm,tas_c)~month,obs,mean)
  h <- aggregate(cbind(pr_mm,tas_c)~month,hist,mean)
  if(!identical(o$month,h$month)) stop('Monthly calibration groups differ.')
  if(any(h$pr_mm==0 & o$pr_mm>0)) stop('Zero modeled monthly precipitation cannot be multiplicatively corrected.')
  ratio <- ifelse(h$pr_mm==0,1,o$pr_mm/h$pr_mm)
  data.frame(month=o$month,pr_factor=ratio,tas_offset=o$tas_c-h$tas_c)
}
apply_scaling <- function(d, factors) {
  i <- match(d$month,factors$month); stopifnot(!anyNA(i))
  d$pr_mm <- d$pr_mm*factors$pr_factor[i]; d$tas_c <- d$tas_c+factors$tas_offset[i]; d
}
# No preselected winner: use a declared skill metric and deterministic tie-breaks.
select_kerman_models <- function(scores,scale=KERMAN_SELECTION_SCALE) {
  rows <- scores[scores$stage=='corrected' & scores$scale==scale,]
  winners <- lapply(c('pr_mm','tas_c'),function(v) {
    z <- rows[rows$variable==v & is.finite(rows$KGE) & is.finite(rows$RMSE),]
    if(!nrow(z)) stop('No model with defined KGE and RMSE for ',v,' at ',scale)
    z <- z[order(-z$KGE,z$RMSE,z$model),]
    z[1,,drop=FALSE]
  })
  do.call(rbind,winners)
}
run_kerman <- function(input,out) {
  d <- read_daily(input,temperature=TRUE)
  obs <- select_daily(d,'Kerman','OBS','historical',HIST)
  corrected <- list(); scores <- list(); factors <- list(); om <- monthly_aggregate(obs)
  for (m in KERMAN_MODELS) {
    hist <- select_daily(d,'Kerman',m,'historical',HIST)
    f <- fit_scaling(obs,hist); factors[[m]] <- data.frame(model=m,f)
    for (s in c('historical',SSP)) {
      raw <- if(s=='historical') hist else select_daily(d,'Kerman',m,s,FUT)
      bc <- apply_scaling(raw,f); corrected[[paste(m,s)]] <- bc
      if(s=='historical') for(stage in c('raw','corrected')) {
        mm <- monthly_aggregate(if(stage=='raw') raw else bc)
        stopifnot(identical(mm[c('year','month')],om[c('year','month')]))
        for(v in c('pr_mm','tas_c')) {
          a <- aggregate(om[[v]],list(month=om$month),mean)$x
          b <- aggregate(mm[[v]],list(month=mm$month),mean)$x
          # Report both paired 600 months and 12 climatological means.
          for(scale in c('paired_days','paired_months','monthly_climatology')) {
            daily <- if(stage=='raw') raw else bc
            z <- switch(scale,paired_days=metrics(obs[[v]],daily[[v]]),paired_months=metrics(om[[v]],mm[[v]]),monthly_climatology=metrics(a,b))
            scores[[length(scores)+1L]] <- data.frame(model=m,stage=stage,variable=v,scale=scale,as.list(z))
          }
        }
      }
    }
  }
  write_table(do.call(rbind,factors),out,'monthly_bias_factors')
  scores <- do.call(rbind,scores)
  write_table(scores,out,'model_skill')
  winners <- select_kerman_models(scores)
  write_table(winners,out,'selected_models')
  selected <- setNames(winners$model,winners$variable)
  annual <- seasonal <- clim <- list()
  for(v in names(selected)) for(s in c('historical',SSP)) {
    m <- selected[[v]]
    x <- if(s=='historical' && KERMAN_BASELINE=='observed') obs else corrected[[paste(m,s)]]
    a <- period_aggregate(x,v); b <- period_aggregate(x,v,TRUE)
    mm <- monthly_aggregate(x); c <- aggregate(mm[[v]],list(month=mm$month),mean); names(c)[2] <- 'value'
    annual[[length(annual)+1L]] <- data.frame(variable=v,model=if(s=='historical' && KERMAN_BASELINE=='observed') 'OBS' else m,scenario=s,a)
    seasonal[[length(seasonal)+1L]] <- data.frame(variable=v,model=if(s=='historical' && KERMAN_BASELINE=='observed') 'OBS' else m,scenario=s,b)
    clim[[length(clim)+1L]] <- data.frame(variable=v,model=if(s=='historical' && KERMAN_BASELINE=='observed') 'OBS' else m,scenario=s,c)
  }
  a <- do.call(rbind,annual); b <- do.call(rbind,seasonal); cl <- do.call(rbind,clim)
  write_table(a,out,'annual_series');write_table(b,out,'seasonal_series');write_table(cl,out,'monthly_climatology')
  trends <- list(); norms <- list(); tests <- list(); kde <- list()
  for(v in names(selected)) for(p in c('annual',SEASON_LABELS)) {
    dat <- if(p=='annual') a else b
    dat <- dat[dat$variable==v & dat$period==p,]
    base <- dat[dat$scenario=='historical',]$value
    grid <- range(dat$value); pad <- max(diff(grid)*.15,1e-6)
    for(s in c('historical',SSP)) {
      z <- dat[dat$scenario==s,]; z <- z[order(z$year),]; x <- z$value
      norms[[length(norms)+1L]] <- data.frame(variable=v,period=p,scenario=s,as.list(normality(x)))
      trends[[length(trends)+1L]] <- data.frame(variable=v,period=p,scenario=s,as.list(mk_test(x)),sen_per_year=sen_slope(x,z$year))
      den <- density(x,from=grid[1]-pad,to=grid[2]+pad,n=512,bw='nrd0',kernel='gaussian')
      kde[[length(kde)+1L]] <- data.frame(variable=v,period=p,scenario=s,value=den$x,density=den$y)
      if(s!='historical') tests[[length(tests)+1L]] <- data.frame(variable=v,period=p,scenario=s,compare_samples(base,x))
    }
  }
  k <- do.call(rbind,kde)
  write_table(do.call(rbind,trends),out,'mann_kendall_sen');write_table(do.call(rbind,norms),out,'normality_lilliefors')
  write_table(do.call(rbind,tests),out,'distribution_tests');write_table(k,out,'kernel_density')
  for(v in names(selected)) {
    unit <- if(v=='pr_mm') 'Precipitation (mm)' else 'Temperature (degrees C)'
    png(file.path(out,paste0(v,'_monthly.png')),width=1400,height=900,res=140)
    plot_lines(cl[cl$variable==v,],'month','value','scenario','Month',unit,'Monthly climatology');dev.off()
    png(file.path(out,paste0(v,'_annual.png')),width=1600,height=1000,res=140)
    plot_lines(a[a$variable==v,],'year','value','scenario','Year',unit,'Annual series');dev.off()
    png(file.path(out,paste0(v,'_density.png')),width=1900,height=1500,res=140)
    par(mfrow=c(2,3),mar=c(4,4,3,1))
    for(p in c('annual',SEASON_LABELS)) plot_lines(k[k$variable==v & k$period==p,],'value','density','scenario',unit,'Density',p,legend_pos='topright')
    dev.off()
  }
  invisible(a)
}
