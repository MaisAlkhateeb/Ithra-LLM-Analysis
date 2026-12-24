# Companion figures for Results 10 and 11. No model is fitted by this file.
source("R/common.R")
require_csv <- function(path) {
  if (!file.exists(outpath(path))) stop("Run 07b_bayesian.R and 08b_posterior.R before plotting.")
  csv_in(outpath(path))
}
a <- require_csv("M4G/posterior_items.csv")
z <- require_csv("M4H/parameter_diagnostics.csv")
cells <- require_csv("M4G/hmc_cells.csv")
diag_table <- require_csv("M4H/chain_diagnostics.csv")
pp <- require_csv("M4H/predictive_cells.csv")
pp_summary <- require_csv("M4H/predictive_summary.csv")
idx <- match(paste(cells$country,cells$item), paste(pp$country,pp$item))
stopifnot(identical(a$item,items), nrow(cells)==300L, sum(cells$valid_n)==193488L,
          !anyNA(idx), !anyDuplicated(idx), all(cells$valid_n==pp$valid_n[idx]),
          all(cells$agree_n==pp$observed_n[idx]), nrow(diag_table)==4L,
          all(diag_table$kept==2000L), all(diag_table$warmup==2000L))
countries <- z[startsWith(z$parameter,"country_"),]
countries$label <- sub("^country_", "", countries$parameter)
countries <- countries[order(-countries$mean),]
stopifnot(nrow(countries)==50L, setequal(countries$label, unique(cells$country)))
review <- any(z$review) || any(diag_table$n_abs_energy_over_100 > 0)
stopifnot(nrow(pp_summary)==1L, pp_summary$draws==8000, pp_summary$cells==300L)
fit_warning <- pp_summary$posterior_predictive_tail < .025 || pp_summary$posterior_predictive_tail > .975
caution <- if (review) "Review model diagnostics" else if (fit_warning) "Check predictive fit" else ""
ink <- "#193B52"; teal <- "#006E71"; gray <- "#506775"
line <- "#CBD9DF"; accent <- "#A64922"
txt <- function(x,y,s,cex=1,style=1,col=ink,adj=0)
  text(x,y,s,adj=c(adj,.5),cex=cex,font=style,col=col)
canvas <- function() {
  par(mar=rep(0,4), family="Helvetica",xaxs="i",yaxs="i")
  plot.new(); plot.window(c(0,100),c(0,100))
}
plot_items <- function() {
  pdf(outpath("M4H/figure_10_item_probabilities.pdf"),width=11,height=7,
      title="Observed and modelled item endorsement",useDingbats=FALSE,pointsize=11)
  on.exit(dev.off(),add=TRUE)
  canvas()
  txt(4,94,"Observed and modelled item endorsement",1.8,2)
  txt(4,88,"Unweighted analysis   /   32,787 eligible AI users   /   193,488 observed ratings",1.06,1,gray)
  if (nzchar(caution)) txt(96,88,caution,1,2,accent,1)
  lab <- c("Share intimate details", "Humanlike interaction", "Feel less alone",
           "Improved offline interactions", "Less need for human contact", "Feel understood")
  lo <- 100*a$probability_u0_low
  hi <- 100*a$probability_u0_high
  mid <- 100*a$probability_u0_mean
  obs <- vapply(items, function(k) {
    b <- cells[cells$item==k,]
    100*sum(b$agree_n)/sum(b$valid_n)
  },numeric(1))
  ticks <- pretty(range(lo,hi,obs),n=6)
  sx <- function(x) 32 + 35*(x-min(ticks))/diff(range(ticks))
  y <- seq(74,24,-10)
  rect(3,79.5,97,85,border=NA,col="#E5EFF3")
  txt(4,82.3,"Survey item",1,2)
  txt(49.5,82.3,"Agreement (%)",1,2,ink,.5)
  txt(77.7,82.3,"Model and 95% CrI",.96,2,ink,.5)
  txt(96,82.3,"Observed",.96,2,ink,1)
  rect(3,y-4.85,97,y+4.85,col=rep(c("white","#F4F7F9"),3),border=NA)
  segments(sx(ticks),19,sx(ticks),79,col=line)
  txt(sx(ticks),16,paste0(ticks,"%"),.93,1,gray,.5)
  txt(4,y,items,1,2);txt(9,y,lab,.96)
  segments(sx(lo),y+1,sx(hi),y+1,lwd=2.3,col=teal)
  points(sx(mid),y+1,pch=16,col=teal,cex=1.3)
  points(sx(obs),y-1,pch=21,col=accent,bg="white",cex=1.1,lwd=1.6)
  txt(77.7,y,sprintf("%.1f [%.1f, %.1f]",mid,lo,hi),1,2,teal,.5)
  txt(96,y,sprintf("%.1f%%",obs),1,1,accent,1)
  points(4.5,10,pch=16,col=teal,cex=1.25)
  txt(6,10,"Posterior mean and 95% credible interval at zero country effect",.95,1,gray)
  points(62,10,pch=21,bg="white",col=accent,cex=1.1,lwd=1.6)
  txt(63.5,10,"Observed percentage among valid ratings",.95,1,gray)
  txt(4,5,"The model holds the country effect at zero. The observed percentage pools participants across all 50 countries.",.94,1,gray)
}
plot_countries <- function() {
  pdf(outpath("M4H/figure_11_country_intercepts.pdf"),width=9.5,height=13,
      title="Country variation in endorsement",useDingbats=FALSE,pointsize=11,encoding="ISOLatin1.enc")
  on.exit(dev.off(),add=TRUE)
  canvas()
  txt(4,96.8,"Country variation in endorsement",1.8,2)
  txt(4,93.9,"Partially pooled country intercepts   /   50 countries   /   8,000 retained draws",1,1,gray)
  if (nzchar(caution)) txt(96,93.9,caution,.92,2,accent,1)
  rect(3,89.2,97,92,border=NA,col="#E5EFF3")
  txt(4,90.6,"Country",.95,2)
  txt(48,90.6,"Difference in log odds",.95,2,ink,.5)
  txt(96,90.6,"Mean and 95% credible interval",.95,2,ink,1)
  ticks <- pretty(range(0,countries$low,countries$high),n=6)
  sx <- function(x) 27+42*(x-min(ticks))/diff(range(ticks))
  yy <- seq(88.1,11,length.out=50)
  rect(3,yy-.78,97,yy+.78,border=NA,col=rep(c("white","#F4F7F9"),25))
  segments(sx(ticks),10,sx(ticks),89,col=line)
  segments(sx(0),10,sx(0),89,col=gray,lwd=1.25,lty=2)
  txt(sx(ticks),8.5,format(ticks,trim=TRUE),.9,1,gray,.5)
  txt(4,yy,countries$label,.9)
  segments(sx(countries$low),yy,sx(countries$high),yy,col=teal,lwd=1.6)
  points(sx(countries$mean),yy,pch=16,cex=.78,col=teal)
  txt(96,yy,sprintf("%.3f  [%.3f, %.3f]",countries$mean,countries$low,countries$high),.91,1,ink,1)
  txt(4,5.4,"Zero represents the common item-specific log odds. Each country intercept shifts all six items by the same amount.",.87,1,gray)
  txt(4,3.3,"Countries are ordered by the posterior mean. These intervals do not test all pairs of countries.",.87,1,gray)
}
plot_items()
plot_countries()
