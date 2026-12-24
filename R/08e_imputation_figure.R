# Plot only completed imputation comparisons. No imputation runs here.
source("R/common.R")
path <- outpath("M4H/sensitivity.csv")
if (!file.exists(path)) stop("Run R/08a_sensitivity.R first.")
s <- csv_in(path)
metrics <- c(items,"Score")
stopifnot(!anyDuplicated(s$measure), all(metrics %in% s$measure))
s <- s[match(metrics,s$measure),,drop=FALSE]
if (!all(is.finite(s$polr_pooled)) || !all(is.finite(s$pmm_pooled)))
  stop("Both imputation results are required. Run 03b_ordinal.R and 03b_pmm.R, then repeat 08a_sensitivity.R.")
stopifnot(all(s$eligible_n==32787), all(s$complete_n==30075),
          s$observed_n[s$measure=="Score"]==32787,
          sum(s$observed_n[s$measure %in% items])==193488,
          all(s$polr_pooled>=s$lowest_possible-1e-6 & s$polr_pooled<=s$highest_possible+1e-6),
          all(s$pmm_pooled>=s$lowest_possible-1e-6 & s$pmm_pooled<=s$highest_possible+1e-6))
plot_change <- function() {
  pdf(outpath("M4H/imputation_comparison.pdf"),width=11,height=7.5,useDingbats=FALSE,
      title="Endorsement and score sensitivity to imputation",pointsize=11)
  on.exit(dev.off(),add=TRUE)
  ink <- "#193B52"; teal <- "#006E71"; gray <- "#506775"; accent <- "#A64922"
  par(mar=rep(0,4),family="Helvetica", xaxs="i", yaxs="i")
  plot.new(); plot.window(c(0,100),c(0,100))
  txt <- function(x,y,msg,sz=.98,ft=1,col=ink,adj=0) text(x,y,msg,adj=c(adj,.5),cex=sz,font=ft,col=col)
  txt(4,95,"How much does imputation change the estimates?",1.78,2)
  txt(4,89,"Each method pools 20 completed datasets. Change is the pooled estimate minus the observed estimate, without survey weights.",1.02,1,gray)
  panel <- function(ix, y, hdr, label, axis_title) {
    rect(3,hdr-2.8,97,hdr+2.8,col="#E5EFF3",border=NA)
    txt(4,hdr,label,.96,2)
    txt(22,hdr,"Observed",.92,2,ink,1)
    txt(35,hdr,"Ordinal",.92,2,teal,1)
    txt(46,hdr,"PMM",.92,2,accent,1)
    txt(73,hdr,axis_title,.96,2,ink,.5)
    a <- s$polr_change[ix]
    b <- s$pmm_change[ix]
    m <- max(.01,abs(c(a,b)))
    ticks <- pretty(c(-m,m),n=6)
    sx <- function(v) 73 + 21*v/max(ticks)
    rect(3,y-3.35,97,y+3.35,border=NA,col=rep_len(c("#FFFFFF","#F4F7F9"),length(y)))
    segments(sx(ticks),min(y)-3.3,sx(ticks),max(y)+3.3,col="#CBD9DF")
    segments(sx(0),min(y)-3.3,sx(0),max(y)+3.3,col=gray,lty=2,lwd=1.35)
    txt(sx(ticks),min(y)-5.9,format(ticks,trim=TRUE),.88,1,gray,.5)
    txt(4,y,s$measure[ix],1,2)
    txt(22,y,sprintf("%.3f",s$observed[ix]),1,1,ink,1)
    txt(35,y,sprintf("%.3f",s$polr_pooled[ix]),1,1,teal,1)
    txt(46,y,sprintf("%.3f",s$pmm_pooled[ix]),1,1,accent,1)
    segments(sx(0),y+.92,sx(a),y+.92,col=teal,lwd=1.8)
    segments(sx(0),y-.92,sx(b),y-.92,col=accent,lwd=1.8)
    points(sx(a),y+.92,col=teal,pch=16,cex=1.22)
    points(sx(b),y-.92,col=accent,pch=17,cex=1.16)
  }
  panel(1:6,seq(77,42,-7),83,"Items (%)","Change in percentage points")
  panel(7,24,30,"Score (1-4)","Change in mean score points")
  points(4.6,11,pch=16,col=teal,cex=1.22)
  txt(6,11,"Ordinal logistic regression",.97,1,teal)
  points(37,11,pch=17,col=accent,cex=1.16)
  txt(38.4,11,"Predictive mean matching (PMM)",.97,1,accent)
  txt(96,11,"Dashed line marks no change.",.93,1,gray,1)
  txt(4,6,"Each item uses its valid answers. Observed scores average four to six ratings per person. Both methods retain all 32,787 eligible users.",.89,1,gray)
}
plot_change()
