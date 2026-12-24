# Run after 07a_gender.R. The two panels have distinct estimands and null values.
source("R/common.R")
src <- outpath("M4G/gender_adjusted.csv")
if (!file.exists(src)) stop("Run R/07a_gender.R first.")
a <- csv_in(src)
stopifnot(identical(a$outcome, c(items, "Score")), all(a$countries==50L),
          all(a$low <= a$estimate & a$estimate <= a$high), all(a$low[1:6]>0),
          length(unique(a$reference))==1, length(unique(a$comparison))==1)
labels <- c("Share intimate details", "Humanlike interaction", "Feel less alone",
            "Improved offline interactions", "Less need for human contact",
            "Feel understood", "Mean score (1-4)")
ink <- "#193B52"; teal <- "#006E71"; gray <- "#506775"; line <- "#CBD9DF"
forest <- function() {
  pdf(outpath("M4G/gender_forest.pdf"), width=11, height=7.5, useDingbats=FALSE,
      title="Gender differences in relational AI use", pointsize=11)
  on.exit(dev.off(), add=TRUE)
  par(mar=rep(0,4),family="Helvetica", xaxs="i", yaxs="i")
  plot.new(); plot.window(c(0,100),c(0,100))
  txt <- function(x,y,s,cex=1,style=1,col=ink,adj=0) text(x,y,s,adj=c(adj,.5),cex=cex,font=style,col=col)
  txt(4,95,"Gender differences in relational AI use",1.85,2)
  txt(4,90,sprintf("%s compared with %s   /   Age and country adjusted   /   50 countries",
                   a$comparison[1], a$reference[1]),1.1,1,gray)
  panel <- function(ix, y, header, caption, axis, ref, logscale=FALSE) {
    rect(3,header-2.6,97,header+2.6,border=NA,col="#E5EFF3")
    txt(4,header,caption,1,2)
    txt(34,header,"Valid n",.94,2,ink,1)
    txt(52,header,if (logscale) "Odds ratio (log scale)" else "Difference in points",.95,2,ink,.5)
    txt(79,header,"Estimate and 95% CI",.95,2,ink,.5)
    txt(96,header,"Holm p",.95,2,ink,1)
    trans <- if (logscale) log else identity
    lim <- range(trans(c(axis,a$low[ix],a$high[ix])))
    sx <- function(x) 37 + 30*(trans(x)-lim[1])/diff(lim)
    bg <- ifelse(seq_along(ix)%%2==0,"#F6F8FA","#FFFFFF")
    rect(3,y-3.2,97,y+3.2,col=bg,border=NA)
    segments(sx(axis),min(y)-3.2,sx(axis),max(y)+3.2,col=line,lwd=.8)
    segments(sx(ref),min(y)-3.2,sx(ref),max(y)+3.2,col=gray,lty=2,lwd=1.2)
    txt(sx(axis),min(y)-5.4,sprintf(if(length(ix)==1) "%.2f" else "%.1f",axis),.85,1,gray,.5)
    for (k in seq_along(ix)) {
      j <- ix[k]; yy <- y[k]
      sig <- a$holm_p_seven[j]<.05
      col <- if (sig) teal else ink
      txt(4,yy,if (logscale) a$outcome[j] else "Sum",.96,2,col)
      txt(8.7,yy,labels[j],.93)
      txt(34,yy,format(a$n[j],big.mark=","),.95,1,gray,1)
      segments(sx(a$low[j]),yy,sx(a$high[j]),yy,col=col,lwd=2.2)
      xx <- sx(c(a$low[j],a$high[j]))
      segments(xx,yy-.63,xx,yy+.63,col=col,lwd=1.2)
      points(sx(a$estimate[j]),yy,pch=if (sig) 18 else 16,cex=if (sig) 1.65 else 1.15,col=col)
      txt(79,yy,sprintf("%.3f  [%.3f, %.3f]",a$estimate[j],a$low[j],a$high[j]),.95,
          if (sig) 2 else 1,col,.5)
      txt(96,yy,if (a$holm_p_seven[j]<.001) "<0.001" else sprintf("%.3f",a$holm_p_seven[j]),
          .95,if (sig) 2 else 1,col,1)
    }
  }
  panel(1:6,seq(77,42,by=-7),83,"A    Item agreement",c(.8,.9,1,1.1,1.2,1.3,1.4),1,TRUE)
  panel(7,24,30,"B    Mean of available ratings",seq(-.10,.10,.05),0)
  segments(4,14,96,14,col=line)
  txt(4,10,"Dashed lines indicate equal odds (1) or equal means (0). A diamond marks Holm-adjusted p < 0.05 across seven comparisons.",.94,1,gray)
  txt(4,6,"Intervals use country-clustered standard errors. Item models use available ratings. The mean uses four to six ratings.",.94,1,gray)
}
forest()
