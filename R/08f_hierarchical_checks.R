source("R/07e_hierarchical.R")

hh_compare <- function(folder) {
  get_tab <- function(stem) csv_in(file.path(folder,paste0(stem,".csv")))
  cells <- get_tab("predictive_cells")
  counts <- get_tab("predictive_counts")
  pars <- get_tab("parameter_diagnostics")
  s <- get_tab("predictive_summary")
  sd <- pars[pars$parameter %in% c("sd_country","sd_item_country","sd_person"),]
  write.csv(sd,file.path(folder,"random_effect_sd.csv"),row.names=FALSE)
  id <- function(x) paste(x$country,x$item,sep="/")
  old <- file.path("output","M4H","predictive_cells.csv")
  datasets <- list(Hierarchical=cells)
  if (file.exists(old)) {
    other <- csv_in(old)
    idx <- match(id(cells),id(other))
    if (nrow(other)==300L && !anyNA(idx) && !anyDuplicated(idx) &&
        all(other$valid_n[idx]==cells$valid_n) && all(other$observed_n[idx]==cells$observed_n)) {
      datasets <- c(list(Baseline=other[idx,]),datasets)
    } else warning("Ignoring the baseline because the country or item counts differ.")
  }
  summary <- do.call(rbind,lapply(names(datasets),function(name) {
    x <- datasets[[name]]
    gap <- 100*x$observed_n/x$valid_n - x$fitted_pct
    data.frame(model=name,cells=nrow(x),outside_95=sum(x$outside),
               mean_abs_gap_pp=mean(abs(gap)),rmse_pp=sqrt(mean(gap^2)))
  }))
  write.csv(summary,file.path(folder,"model_comparison.csv"),row.names=FALSE)
  print(summary)
  print(sd,row.names=FALSE)
  print(s)
  if (s$posterior_predictive_tail<.025 || s$posterior_predictive_tail>.975 ||
      s$count_predictive_tail<.025 || s$count_predictive_tail>.975)
    warning("Extreme predictive discrepancy. Inspect both types of check before interpreting.")
  # Two panels on one page. Intervals describe replicated counts at observed
  # response availability, conditional on the countries represented here.
  pdf(file.path(folder,"predictive_checks.pdf"),width=11,height=7.5,useDingbats=FALSE)
  on.exit(dev.off())
  navy <- "#15304A"
  teal <- "#087769"
  red <- "#B14424"
  par(oma=c(4,2,6,2),mar=c(4,5,3,1),mfrow=c(1,2),fg=navy,col.axis=navy,col.lab=navy,
      col.main=navy,las=1,bty="n",family="Helvetica")
  gaps <- lapply(datasets,function(x) abs(100*x$observed_n/x$valid_n-x$fitted_pct))
  cols <- if (length(gaps)==2) c("#8596AE",teal) else teal
  plot(NA,xlim=c(0,max(1,unlist(gaps))),ylim=c(0,100),xaxs="i",yaxs="i",
       xlab="Absolute error in percentage points",ylab="",main="A   Country and item estimates",cex.main=1.1)
  abline(h=seq(0,100,20),col="#DCE4EA")
  for (i in seq_along(gaps)) lines(c(0,sort(gaps[[i]])),100*(0:300)/300,
                                  type="s",col=cols[i],lwd=2.3)
  mtext("Cumulative share of 300 cells (%)",side=2,line=3,las=0,cex=.85)
  legend("bottomright",legend=sprintf("%s   MAE %.2f pp",names(gaps),summary$mean_abs_gap_pp),
         col=cols,lwd=2.3,bty="n",cex=.85)
  base <- ave(counts$observed_n,counts$answered,FUN=sum)
  pos <- rev(seq_len(nrow(counts)))+6-counts$answered
  lo <- 100*(counts$predictive_low-counts$fitted_n)/base
  hi <- 100*(counts$predictive_high-counts$fitted_n)/base
  gap <- 100*(counts$observed_n-counts$fitted_n)/base
  span <- max(abs(c(gap,lo,hi)))*1.1
  plot(NA,xlim=c(-span,span),ylim=range(pos)+c(-.7,.7),yaxt="n",
       ylab="",xlab="Observed minus fitted share (pp)",main="B   Endorsements per person",cex.main=1.1)
  axis(2,at=pos,labels=paste(counts$endorsed,"of",counts$answered),tick=FALSE,cex.axis=.8)
  abline(v=0,col="#8194A6",lty=2)
  segments(lo,pos,hi,pos,lwd=3,col="#B7CCD8")
  points(gap,pos,pch=19,col=ifelse(counts$outside,red,teal),cex=.95)
  mtext("Bayesian model checks",side=3,outer=TRUE,adj=0,line=3.1,cex=1.5,font=2,col=navy)
  mtext("Observed item agreement   /   32,787 participants   /   50 countries   /   8,000 posterior draws",
        side=3,outer=TRUE,adj=0,line=1.2,cex=.94,col=navy)
  mtext(sprintf("Outside 95%% predictive intervals     Country and item counts   %d of 300      |      Endorsement counts   %d of 18",
        s$cells_outside,s$count_bins_outside),side=1,outer=TRUE,adj=0,cex=.93,line=.8,font=2,col=navy)
  mtext("A steeper curve indicates smaller errors. Bars show 95% predictive intervals. Rust points fall outside them. Both checks use the fitted sample.",
        side=1,outer=TRUE,adj=0,line=2.3,cex=.78,col=navy)
}

local({
  d <- hh_study()
  folder <- hh_folder()
  chains <- hh_fit(hh_data(d),folder,read_only=TRUE)
  hh_report(d,chains,folder)
  hh_compare(folder)
})
