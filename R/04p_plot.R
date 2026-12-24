# One percentage colour scale for both endpoints. Differences use printed
# signed values so that their direction is visible in greyscale too.
paired_heatmap <- function(country, region, overall, path) {
  grDevices::pdf(path,width=11.7,height=15.5,family="Helvetica",
                 useDingbats=FALSE,title="Ithra 2026 | Four-of-six endorsement")
  on.exit(grDevices::dev.off(),add=TRUE)
  par(mar=rep(0,4),xaxs="i",yaxs="i")
  plot.new()
  plot.window(xlim=c(0,100),ylim=c(0,70))
  ink <- "#15374B"
  mid <- "#386176"
  scale <- grDevices::colorRampPalette(c("#F4F9FB","#B6DFEB","#6AAEC6","#286C90","#113551"))(101)
  label <- function(x,y,s,adj=.5,size=.85,bold=FALSE,col=ink)
    text(x,y,s,adj=c(adj,.5),cex=size,font=if(bold) 2L else 1L,col=col)
  label(2,68.4,"Agreement with at least four of six AI dependency items",0,1.55,TRUE)
  label(2,67,"AI users aged 18 to 84 with at least four substantive answers. The same respondents enter both estimates.",0,.92,FALSE,mid)
  x <- c(44,53,62,74,83,92)
  fields <- c("Agree_unweighted_pct","Agree_weighted_pct","Agree_difference_pp",
              "Strong_unweighted_pct","Strong_weighted_pct","Strong_difference_pp")
  for (k in 1:2) {
    center <- x[3*k-1]
    rect(center-13.4,65.1,center+13.4,66.2,col=ink,border=NA)
    label(center,65.65,c("Somewhat or strongly agree","Strongly agree only")[k],.5,.87,TRUE,"white")
  }
  label(2,64.45,"Region or country",0,.86,TRUE)
  label(38.5,64.45,"Users",1,.86,TRUE)
  label(x,64.45,rep(c("Unweighted","Weighted","Diff. (pp)"),2),.5,.78,TRUE)
  draw <- function(z,y,name,header=FALSE) {
    if (header) rect(1.5,y-.47,97,y+.47,col="#E5EFF4",border=NA)
    label(if (header) 2 else 3.5,y,name,0,.80,header)
    label(38.5,y,format(z$N,big.mark=","),1,.80,header)
    v <- as.numeric(z[1,fields])
    for (j in c(1,2,4,5)) {
      rect(x[j]-4.45,y-.47,x[j]+4.45,y+.47,col=scale[round(v[j])+1L],border=NA)
      label(x[j],y,sprintf("%.2f%%",v[j]),.5,.81,header,if (v[j]>57) "white" else ink)
    }
    for (j in c(3,6)) {
      difference <- if (abs(v[j])<.005) "0.00" else sprintf("%+.2f",v[j])
      label(x[j],y,difference,.5,.81,header)
    }
  }
  y <- 63.35
  draw(overall,y,"All countries",TRUE)
  for (i in seq_len(nrow(region))) {
    area <- region$Region[i]
    y <- y-1.19
    draw(region[i,],y,area,TRUE)
    z <- country[country$Region==area,]
    for (j in order(-z$Agree_weighted_pct,z$Country)) {
      y <- y-1
      draw(z[j,],y,z$Country[j])
    }
  }
  segments(2,y-.85,97,y-.85,col="#93ACBE")
  label(2,y-1.6,"The difference is weighted minus unweighted prevalence in percentage points, calculated before rounding.",0,.81,FALSE,mid)
  label(2,y-2.6,"Country rates use the original survey weights in the weighted columns. Regional and overall rows give each country equal weight.",0,.81,FALSE,mid)
  label(2,y-3.6,"Darker cells indicate higher prevalence. A Don't know response contributes no agreement to the count.",0,.81,FALSE,mid)
}
