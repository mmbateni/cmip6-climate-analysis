# Paper 2: annual maxima of rolling mean precipitation (mm/day), rank scaling,
# pooled GEV, conditional return levels and changes in event frequency.
annual_maxima <- function(d,durations=DURATIONS) {
  d <- d[order(d$date),]; out <- list()
  for (y in unique(d$year)) {
    x <- d$pr_mm[d$year==y]
    for(k in durations) {
      # Windows are confined to the calendar year; no partial windows.
      z <- stats::filter(x,rep(1/k,k),sides=1)
      out[[length(out)+1L]] <- data.frame(year=y,duration_h=k*24L,amp_mm_day=max(z,na.rm=TRUE))
    }
  }
  do.call(rbind,out)
}
rank_factor <- function(obs,sim) {
  stopifnot(length(obs)==length(sim),all(is.finite(obs)),all(is.finite(sim)))
  o <- sort(obs,decreasing=TRUE); s <- sort(sim,decreasing=TRUE)
  if(any(s<=0)) stop('Rank-based scaling undefined with zero modeled AMP; review dry-year handling.')
  mean(o/s)
}
rank_nrmse <- function(obs,sim) {
  span <- diff(range(obs)); if(span<=0) return(NA_real_)
  sqrt(mean((sort(obs)-sort(sim))^2))/span
}
pooled_trend <- function(d,method=IDF_TREND_METHOD) {
  a <- aggregate(amp_mm_day~year,d,mean); a <- a[order(a$year),]
  if(method=='annual_mean') return(mk_test(a$amp_mm_day))
  if(method!='pooled_cross_year') stop('Unknown trend method.')
  # Sensitivity only: stratified pair score excludes same-year comparisons.
  # Approximate permutation p-value preserves all five values in each year.
  x <- split(d$amp_mm_day,d$year); n <- length(x)
  mat <- matrix(0,n,n)
  for(i in seq_len(n-1)) for(j in (i+1):n) {
    mat[i,j] <- sum(sign(outer(x[[j]],x[[i]],'-')));mat[j,i] <- -mat[i,j]
  }
  score <- function(idx) sum(mat[idx,idx][upper.tri(mat)])
  s <- score(seq_len(n)); set.seed(4021)
  null <- replicate(1999,score(sample.int(n)))
  z <- if(sd(null)==0) 0 else s/sd(null)
  c(S=s,Z=z,p_value=(1+sum(abs(null)>=abs(s)))/(length(null)+1))
}
fit_gev <- function(d,nonstationary) {
  # Center and scale time to improve conditioning, preserving linear trends.
  center <- mean(range(d$year)); span <- diff(range(d$year))/2
  d$t <- (d$year-center)/span
  f <- if(nonstationary) ~t else ~1
  fit <- extRemes::fevd(d$amp_mm_day,data=d,type='GEV',method='MLE',
                       location.fun=f,scale.fun=f,shape.fun=~1,use.phi=FALSE)
  p <- fit$results$par
  if(!is.null(fit$results$convergence) && fit$results$convergence!=0) stop('GEV optimizer did not converge.')
  if(length(p)!=(if(nonstationary) 5L else 3L)) stop('Unexpected GEV coefficient count.')
  if(any(!is.finite(p))) stop('Non-finite GEV parameters.')
  # extRemes orders coefficients by location, scale, shape.
  co <- if(nonstationary) unname(p) else c(p[1],0,p[2],0,p[3])
  names(co) <- c('mu0','mu1','sigma0','sigma1','shape')
  if(any(co['sigma0']+co['sigma1']*d$t<=0)) stop('Non-positive linear GEV scale.')
  list(fit=fit,co=co,center=center,span=span,nonstationary=nonstationary)
}
gev_at <- function(f,year) {
  t <- (year-f$center)/f$span; p <- f$co
  mu <- unname(p['mu0']+p['mu1']*t); sigma <- unname(p['sigma0']+p['sigma1']*t)
  if(any(sigma<=0)) stop('Invalid GEV scale at evaluation year.')
  list(mu=mu,sigma=sigma,shape=unname(p['shape']))
}
gev_quantile <- function(prob,mu,sigma,shape) {
  stopifnot(all(prob>0 & prob<1),all(sigma>0))
  y <- -log(-log(prob))
  if(abs(shape)<1e-8) mu+sigma*y else mu+sigma*expm1(shape*y)/shape
}
gev_survival <- function(x,mu,sigma,shape) {
  if(abs(shape)<1e-8) return(-expm1(-exp(-(x-mu)/sigma)))
  a <- 1+shape*(x-mu)/sigma
  ans <- rep(if(shape>0) 1 else 0,length(a)); ok <- a>0
  ans[ok] <- -expm1(-exp(-log(a[ok])/shape));ans
}
return_level <- function(f,T,year) {
  p <- gev_at(f,year);gev_quantile(1-1/T,p$mu,p$sigma,p$shape)
}
future_return_period <- function(f,level,year) {
  p <- gev_at(f,year); 1/gev_survival(level,p$mu,p$sigma,p$shape)
}
reference_year <- function(years) switch(IDF_REFERENCE,midpoint=mean(range(years)),first=min(years),last=max(years),stop('Unknown IDF_REFERENCE.'))
# Report the computed relative change without clipping or expected ranges.
intensity_percent_change <- function(historical,future) {
  ifelse(historical>0,100*(future/historical-1),NA_real_)
}
run_idf <- function(input,out) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  d <- read_daily(input); scenarios <- c('historical',SSP[1:3])
  raw <- list(); bc <- list(); factors <- list(); errors <- list(); observed <- list()
  for(st in STATIONS) {
    o <- annual_maxima(select_daily(d,st,'OBS','historical',HIST))
    observed[[st]] <- data.frame(station=st,model='OBS',scenario='historical',o)
    for(m in IDF_MODELS) {
      h <- annual_maxima(select_daily(d,st,m,'historical',HIST))
      f <- vapply(DURATIONS*24L,function(k) rank_factor(o$amp_mm_day[o$duration_h==k],h$amp_mm_day[h$duration_h==k]),numeric(1))
      for(k in seq_along(f)) {
        dur <- DURATIONS[k]*24L; a <- o$amp_mm_day[o$duration_h==dur]; b <- h$amp_mm_day[h$duration_h==dur]
        factors[[length(factors)+1L]] <- data.frame(station=st,model=m,duration_h=dur,factor=f[k])
        errors[[length(errors)+1L]] <- data.frame(station=st,model=m,duration_h=dur,
          nRMSE_raw=rank_nrmse(a,b),nRMSE_corrected=rank_nrmse(a,b*f[k]))
      }
      for(s in scenarios) {
        x <- if(s=='historical') h else annual_maxima(select_daily(d,st,m,s,FUT))
        x <- data.frame(station=st,model=m,scenario=s,x)
        raw[[length(raw)+1L]] <- x
        x$amp_mm_day <- x$amp_mm_day*f[match(x$duration_h,DURATIONS*24L)]
        bc[[length(bc)+1L]] <- x
      }
    }
  }
  o <- do.call(rbind,observed); r <- do.call(rbind,raw); b <- do.call(rbind,bc)
  write_table(o,out,'observed_amp');write_table(r,out,'raw_amp');write_table(b,out,'corrected_pooled_amp')
  write_table(do.call(rbind,factors),out,'rank_bias_factors');write_table(do.call(rbind,errors),out,'model_nrmse')
  trends <- list(); params <- list(); fits <- list(); curves <- list(); annual <- list(); failures <- list()
  for(st in STATIONS) for(k in DURATIONS*24L) for(s in scenarios) {
    x <- b[b$station==st & b$duration_h==k & b$scenario==s,]
    stopifnot(nrow(x)==length(IDF_MODELS)*50L,all(table(x$year)==length(IDF_MODELS)))
    tr <- pooled_trend(x); ns <- tr['p_value']<ALPHA
    trends[[length(trends)+1L]] <- data.frame(station=st,duration_h=k,scenario=s,method=IDF_TREND_METHOD,as.list(tr),nonstationary=ns,n=nrow(x))
    key <- paste(st,k,s,sep='|')
    f <- tryCatch(fit_gev(x,ns),error=function(e)e)
    if(inherits(f,'error')) {
      failures[[length(failures)+1L]] <- data.frame(station=st,duration_h=k,scenario=s,error=conditionMessage(f));next
    }
    fits[[key]] <- f
    params[[length(params)+1L]] <- data.frame(station=st,duration_h=k,scenario=s,nonstationary=ns,center=f$center,half_span=f$span,as.list(f$co))
    yrs <- sort(unique(x$year)); y <- reference_year(yrs)
    curves[[length(curves)+1L]] <- data.frame(station=st,duration_h=k,scenario=s,reference_year=y,return_period=RETURN_PERIODS,intensity_mm_day=return_level(f,RETURN_PERIODS,y))
    g <- expand.grid(year=yrs,return_period=RETURN_PERIODS)
    g$intensity_mm_day <- return_level(f,g$return_period,g$year)
    annual[[length(annual)+1L]] <- data.frame(station=st,duration_h=k,scenario=s,g)
  }
  write_table(do.call(rbind,trends),out,'mk_trends')
  write_table(if(length(failures)) do.call(rbind,failures) else data.frame(station=character(),duration_h=integer(),scenario=character(),error=character()),out,'fit_failures')
  if(!length(fits)) stop('All GEV fits failed; see fit_failures.csv.')
  saveRDS(fits,file.path(out,'gev_fits.rds'));write_table(do.call(rbind,params),out,'gev_parameters')
  c <- do.call(rbind,curves);write_table(c,out,'idf_return_levels');write_table(do.call(rbind,annual),out,'idf_annual_return_levels')
  h <- c[c$scenario=='historical',c('station','duration_h','return_period','intensity_mm_day')];names(h)[4]<-'historical_intensity'
  change <- merge(c[c$scenario!='historical',],h,by=c('station','duration_h','return_period'))
  change$percent_change <- intensity_percent_change(change$historical_intensity,change$intensity_mm_day)
  write_table(change,out,'intensity_changes')
  rp <- change[change$return_period==100,];rp$future_return_period <- NA_real_
  for(i in seq_len(nrow(rp))) {
    key <- paste(rp$station[i],rp$duration_h[i],rp$scenario[i],sep='|')
    rp$future_return_period[i] <- future_return_period(fits[[key]],rp$historical_intensity[i],rp$reference_year[i])
  }
  rp$frequency_multiplier <- 100/rp$future_return_period;write_table(rp,out,'historical_100yr_event_changes')
  plot_idf(o,r,b,c,rp,out)
  if(length(failures)) warning(length(failures),' GEV fits failed; see fit_failures.csv. Outputs are partial.')
  invisible(c)
}
plot_idf <- function(o,r,b,curves,rp,out) {
  for(k in DURATIONS*24L) {
    png(file.path(out,paste0('amp_boxplots_',k,'h.png')),width=2400,height=1800,res=150)
    par(mfrow=c(ceiling(length(STATIONS)/min(4,length(STATIONS))),min(4,length(STATIONS))),mar=c(8,4,2,1))
    for(st in STATIONS) {
      sub <- function(d) d[d$station==st & d$duration_h==k & d$scenario=='historical',]
      raw <- sub(r); corrected <- sub(b)
      z <- c(setNames(lapply(IDF_MODELS,function(m) raw$amp_mm_day[raw$model==m]),paste0(IDF_MODELS,' raw')),
             list(Observed=sub(o)$amp_mm_day),
             setNames(lapply(IDF_MODELS,function(m) corrected$amp_mm_day[corrected$model==m]),paste0(IDF_MODELS,' BC')))
      boxplot(z,las=2,cex.axis=.62,main=st,ylab='AMP (mm/day)',col=c(rep('#D55E00',length(IDF_MODELS)),'grey70',rep('#0072B2',length(IDF_MODELS))))
    };dev.off()
    png(file.path(out,paste0('idf_',k,'h.png')),width=2400,height=1800,res=150)
    par(mfrow=c(ceiling(length(STATIONS)/min(4,length(STATIONS))),min(4,length(STATIONS))),mar=c(4,4,3,1))
    for(st in STATIONS) plot_lines(curves[curves$station==st & curves$duration_h==k,], 'return_period','intensity_mm_day','scenario','Return period (years)','Intensity (mm/day)',st,log='x')
    dev.off()
  }
  png(file.path(out,'return_period_changes.png'),width=2400,height=1600,res=150)
  par(mfrow=c(1,3),mar=c(9,4,3,1))
  for(k in DURATIONS*24L) {
    x <- rp[rp$duration_h==k,]; mat <- matrix(NA_real_,nrow=3,ncol=length(STATIONS),dimnames=list(SSP[1:3],STATIONS))
    for(i in seq_len(nrow(x))) mat[x$scenario[i],x$station[i]] <- if(is.finite(x$future_return_period[i])) x$future_return_period[i] else NA_real_
    if(!any(is.finite(mat))) {plot.new();title(main=paste(k,'h: no finite values'));next}
    barplot(mat,beside=TRUE,las=2,cex.names=.7,col=scenario_colors[SSP[1:3]],ylim=c(0,max(100,mat,na.rm=TRUE)*1.05),main=paste(k,'h'),ylab='Future return period (years)')
    abline(h=100,lty=2);legend('topright',legend=SSP[1:3],fill=scenario_colors[SSP[1:3]],bty='n',cex=.7)
  };dev.off()
}
