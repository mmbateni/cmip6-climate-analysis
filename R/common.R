# Shared input, aggregation, diagnostics and plotting helpers.
read_daily <- function(path, temperature=FALSE) {
  if (!file.exists(path)) stop('Missing input: ', path, '. See data/README.md or run demo.')
  d <- read.csv(path, stringsAsFactors=FALSE, check.names=FALSE)
  req <- c('station','model','scenario','date','pr_mm', if (temperature) 'tas_c')
  if (!all(req %in% names(d))) stop('Missing columns in ', path, ': ', paste(setdiff(req,names(d)),collapse=', '))
  d <- d[,req]; d$date <- as.Date(d$date, format='%Y-%m-%d')
  if (anyNA(d) || any(!nzchar(d$station)) || any(!nzchar(d$model)) || any(!nzchar(d$scenario))) stop('Missing or blank input values: ', path)
  if (!is.numeric(d$pr_mm) || any(!is.finite(d$pr_mm) | d$pr_mm < 0)) stop('Precipitation must be finite and nonnegative (mm/day).')
  if (temperature && (!is.numeric(d$tas_c) || any(!is.finite(d$tas_c)))) stop('Temperature must be finite (degrees C).')
  if (anyDuplicated(d[c('station','model','scenario','date')])) stop('Duplicate daily records: ',path)
  d$year <- as.integer(format(d$date,'%Y')); d$month <- as.integer(format(d$date,'%m'))
  d[order(d$station,d$model,d$scenario,d$date),]
}
select_daily <- function(d, station, model, scenario, years) {
  x <- d[d$station==station & d$model==model & d$scenario==scenario & d$year %in% years,]
  expected <- seq(as.Date(sprintf('%d-01-01',min(years))),as.Date(sprintf('%d-12-31',max(years))),by='day')
  if (!identical(as.numeric(x$date),as.numeric(expected))) stop('Incomplete Gregorian daily series: ',station,' / ',model,' / ',scenario)
  x
}
write_table <- function(x, out, name) {
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  write.csv(x, file.path(out,paste0(name,'.csv')),row.names=FALSE,na='')
}
monthly_aggregate <- function(d) {
  pr <- aggregate(pr_mm~year+month,d,sum)
  if ('tas_c' %in% names(d)) pr <- merge(pr,aggregate(tas_c~year+month,d,mean),by=c('year','month'))
  pr[order(pr$year,pr$month),]
}
period_aggregate <- function(d, variable, seasonal=FALSE) {
  d$period <- if (seasonal) SEASON_LABELS[(d$month %% 12L) %/% 3L + 1L] else 'annual'
  a <- aggregate(d[[variable]],list(year=d$year,period=d$period),if(variable=='pr_mm') sum else mean)
  names(a)[3] <- 'value'; a[order(a$period,a$year),]
}
metrics <- function(obs, sim) {
  stopifnot(length(obs)==length(sim), all(is.finite(obs)),all(is.finite(sim)))
  r <- if(sd(obs)>0 && sd(sim)>0) cor(obs,sim) else NA_real_
  # Standard KGE (2009): signed Pearson correlation, SD ratio, mean ratio.
  # All four metrics use the same paired sample.
  kge <- if(mean(obs)!=0 && sd(obs)>0) 1-sqrt((r-1)^2+(mean(sim)/mean(obs)-1)^2+(sd(sim)/sd(obs)-1)^2) else NA_real_
  c(r=r,RMSE=sqrt(mean((sim-obs)^2)),ME=mean(sim-obs),KGE=kge)
}
mk_test <- function(x) {
  stopifnot(length(x)>1,all(is.finite(x)))
  n <- length(x); s <- sum(vapply(seq_len(n-1L),function(i) sum(sign(x[(i+1L):n]-x[i])),numeric(1)))
  ties <- as.numeric(table(x)); v <- (n*(n-1)*(2*n+5)-sum(ties*(ties-1)*(2*ties+5)))/18
  z <- if(v==0 || s==0) 0 else (s-sign(s))/sqrt(v)
  c(S=s,Z=z,p_value=2*pnorm(-abs(z)))
}
sen_slope <- function(x,year=seq_along(x)) {
  stopifnot(length(x)==length(year),all(diff(year)>0))
  ij <- combn(seq_along(x),2); median((x[ij[2,]]-x[ij[1,]])/(year[ij[2,]]-year[ij[1,]]))
}
normality <- function(x) {
  if(sd(x)==0) return(c(D=NA_real_,p_value=NA_real_))
  t <- nortest::lillie.test(x); c(D=unname(t$statistic),p_value=t$p.value)
}
# Levene / Brown-Forsythe test of dispersion, not robust ANOVA of raw means.
variance_test <- function(x,y,center=median) {
  stopifnot(length(x)>1,length(y)>1,all(is.finite(c(x,y))))
  g <- factor(rep(c('historical','future'),c(length(x),length(y))))
  a <- c(x,y); dev <- abs(a-ave(a,g,FUN=center))
  if(length(unique(dev))==1L) return(c(F=NA_real_,p_value=NA_real_))
  v <- summary(aov(dev~g))[[1]]
  c(F=v[1,'F value'],p_value=v[1,'Pr(>F)'])
}
compare_samples <- function(x,y,alpha=ALPHA) {
  np <- c(normality(x)['p_value'],normality(y)['p_value'])
  normal <- all(is.finite(np) & np>=alpha)
  a <- c(x,y); center <- if(normal) mean else median
  v <- variance_test(x,y,center); vp <- unname(v['p_value']); vf <- unname(v['F'])
  if(length(unique(a))==1L) {
    return(data.frame(mean_hist=mean(x),mean_future=mean(y),sd_hist=sd(x),sd_future=sd(y),
      location_test='Not estimable: identical constant samples',location_stat=NA_real_,location_p=NA_real_,
      variance_test='Not estimable: identical constant samples',variance_F=NA_real_,variance_p=NA_real_))
  }
  if(normal) {
    equal <- is.finite(vp) && vp>=alpha
    t <- t.test(x,y,var.equal=equal); method <- if(equal) 'Student t' else 'Welch t'
  } else { t <- wilcox.test(x,y,exact=FALSE,correct=TRUE); method <- 'Mann-Whitney U' }
  data.frame(mean_hist=mean(x),mean_future=mean(y),sd_hist=sd(x),sd_future=sd(y),
    location_test=method,location_stat=unname(t$statistic),location_p=t$p.value,
    variance_test=if(normal) 'Levene (mean)' else 'Brown-Forsythe (median)',variance_F=vf,variance_p=vp)
}
scenario_colors <- c(historical='#222222','SSP1-2.6'='#0072B2','SSP2-4.5'='#009E73','SSP3-7.0'='#E69F00','SSP5-8.5'='#D55E00')
plot_lines <- function(groups,xcol,ycol,gcol,xlab,ylab,title,log='',legend_pos='topleft') {
  xx <- groups[[xcol]]; yy <- groups[[ycol]]; ok <- is.finite(xx)&is.finite(yy)
  if(!any(ok)) {plot.new();title(main=title);return(invisible(NULL))}
  plot(range(xx[ok]),range(yy[ok]),type='n',xlab=xlab,ylab=ylab,main=title,log=log)
  ids <- unique(groups[[gcol]])
  for (g in ids) {z <- groups[groups[[gcol]]==g,]; z <- z[order(z[[xcol]]),]; lines(z[[xcol]],z[[ycol]],col=scenario_colors[g],lwd=2)}
  legend(legend_pos,legend=ids,col=scenario_colors[ids],lty=1,lwd=2,bty='n',cex=.75)
}
