# Run from root: Rscript tests/test_methods.R
source('config/settings.R');source('R/common.R');source('R/Persian_Paper.R');source('R/NHaz.R')
near <- function(x,y) isTRUE(all.equal(unname(x),unname(y),tolerance=1e-8))
stopifnot(near(metrics(1:5,1:5),c(1,0,0,1)),mk_test(1:50)['p_value']<.05,near(mk_test(rep(1,50))['p_value'],1),near(sen_slope(2*(1:50)),2))
o <- data.frame(month=rep(1:12,each=2),pr_mm=2,tas_c=15)
h <- data.frame(month=o$month,pr_mm=1,tas_c=18)
f <- fit_scaling(o,h);z <- apply_scaling(h,f)
stopifnot(near(z$pr_mm,o$pr_mm),near(z$tas_c,o$tas_c),near(rank_factor(c(8,4,2),c(4,2,1)),2),near(rank_nrmse(1:5,1:5),0))
d <- data.frame(date=as.Date('2000-01-01')+0:4,year=2000,pr_mm=c(1,6,9,0,0))
a <- annual_maxima(d)
stopifnot(near(a$amp_mm_day,c(9,7.5,16/3)))
for(shape in c(-.2,0,.2)) {
  p <- c(.5,.8,.9,.99);q <- gev_quantile(p,10,2,shape)
  stopifnot(near(gev_survival(q,10,2,shape),1-p))
}
stopifnot(near(gev_survival(100,10,2,-.2),0),near(gev_survival(-100,10,2,.2),1))
if(requireNamespace('extRemes',quietly=TRUE)) {
  set.seed(18);d <- data.frame(year=rep(1965:2014,each=5));d$amp_mm_day <- gev_quantile(runif(nrow(d),.001,.999),20,3,.1)
  g <- fit_gev(d,FALSE);stopifnot(near(future_return_period(g,return_level(g,100,1990),1990),100))
  d$amp_mm_day <- d$amp_mm_day+.2*(d$year-1965)
  g <- fit_gev(d,TRUE);stopifnot(near(future_return_period(g,return_level(g,100,1990),1990),100))
}
# Independent mathematical fixtures, not values reported in either paper.
# Same mean, perfect correlation, but changed SD: KGE must penalize spread.
obs <- 10+c(-2,-1,0,1,2); sim <- 10+1.5*(obs-10)
met <- metrics(obs,sim)
stopifnot(near(met['r'],1),near(met['ME'],0),near(met['KGE'],.5),
          near(met['RMSE'],sqrt(mean((sim-obs)^2))))
# Signed correlation: reversed anomalies are not a perfect model.
stopifnot(near(metrics(obs,20-obs)['KGE'],-1))
# RMSE decomposition for the same paired sample (sample SD convention).
sim <- c(8,11,9,14,13); n <- length(obs); met <- metrics(obs,sim)
stopifnot(near(met['RMSE']^2,met['ME']^2+(n-1)/n*(sd(obs)^2+sd(sim)^2-2*met['r']*sd(obs)*sd(sim))))
# Equal spread with shifted location: variance tests must not test raw means.
x <- c(0,0,1,1,2,4,8,10); y <- x+100
stopifnot(near(variance_test(x,y,median)['F'],0),near(variance_test(x,y,median)['p_value'],1),
          near(variance_test(x,y,mean)['F'],0))
# Verify Brown-Forsythe against an independently constructed ANOVA on deviations.
y <- 4*x; group <- factor(rep(1:2,each=length(x)))
dev <- c(abs(x-median(x)),abs(y-median(y)))
expected <- summary(aov(dev~group))[[1]]
stopifnot(near(variance_test(x,y,median)['F'],expected[1,'F value']))
if(requireNamespace('nortest',quietly=TRUE)) {
  x <- c(rep(0,30),1:20); y <- x+50
  z <- compare_samples(x,y)
  stopifnot(z$variance_test=='Brown-Forsythe (median)',near(z$variance_p,1),z$location_p<.05)
}
# Model choice responds to data, not model names or reported winners.
scores <- expand.grid(model=c('A','B'),variable=c('pr_mm','tas_c'),stringsAsFactors=FALSE)
scores$stage <- 'corrected'; scores$scale <- 'paired_months'
scores$KGE <- c(.1,.8,.9,.2); scores$RMSE <- c(4,2,1,3)
stopifnot(identical(select_kerman_models(scores)$model,c('B','A')))
scores$KGE <- c(.8,.1,.2,.9)
stopifnot(identical(select_kerman_models(scores)$model,c('A','B')))
# Distinct duration series and independent trend screening, no shared indexing.
# Keep daily maxima constant but increase adjacent-day rainfall each year.
d <- do.call(rbind,lapply(1:20,function(i) data.frame(
  date=as.Date(sprintf('%d-01-01',1990+i))+0:4,year=1990+i,pr_mm=c(0,40,i,i,0))))
a <- annual_maxima(d)
for(k in c(24,48,72)) {
  z <- a[a$duration_h==k,]
  stopifnot(nrow(z)==20L)
  expected <- switch(as.character(k),'24'=rep(40,20),'48'=(40+1:20)/2,'72'=(40+2*(1:20))/3)
  stopifnot(near(z$amp_mm_day,expected))
  tr <- pooled_trend(z,'annual_mean')
  stopifnot(if(k==24) near(tr['p_value'],1) else tr['p_value']<.05)
}
# Specifically distinguish the 48-h and 72-h trend decisions on pooled data:
# 48-h maxima are constant while 72-h maxima increase.
d$pr_mm <- rep(c(0,40,20,0,0),20)
d$pr_mm[seq(4,nrow(d),by=5)] <- 1:20
a <- annual_maxima(d)
pool <- do.call(rbind,lapply(1:5,function(m) transform(a,model=paste0('M',m))))
tr48 <- pooled_trend(pool[pool$duration_h==48,],'annual_mean')
tr72 <- pooled_trend(pool[pool$duration_h==72,],'annual_mean')
stopifnot(near(tr48['p_value'],1),tr72['p_value']<.05)
# Relative changes can exceed any previously reported percentage.
stopifnot(near(intensity_percent_change(c(10,10,10),c(5,15,30)),c(-50,50,200)))
cat('Method checks passed.\n')
