# One scale and one fixed ordering across the nine panels.
# No cell is excluded from the tabular outputs because of its size.
m4d_heatmaps <- function(rates, ranks, path) {
  grDevices::pdf(file=path, width=9.6, height=14.4, pointsize=10,
                 useDingbats=FALSE, family="Helvetica", title="Ithra 2026 | Unweighted item agreement")
  on.exit(grDevices::dev.off(), add=TRUE)
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
  ink <- "#132F46"
  secondary <- "#466177"
  ramp <- grDevices::colorRampPalette(c("#F6F9FB","#D7EEF0","#91D5CF","#419C9D","#18566C","#10364F"))(101)
  col4 <- function(p) ramp[1+pmin(100,pmax(0,round(p)))]
  label <- function(x,y,s,size=1,col=ink,font=1,adj=0) {
    text(x,y,s,cex=size,col=col,font=font,adj=c(adj,0.5))
  }
  areas <- sort(unique(rates$Region[rates$Level=="Region"]))
  places <- c("All participants",areas,ranks$Country)
  first_country <- length(areas)+2L
  x0 <- 37
  w <- 9.95
  mid <- x0+w*(0.5+0:5)
  ys <- c(131.5,127.2-(seq_along(areas)-1)*1.91,111.5-(seq_len(nrow(ranks))-1)*1.98)
  labels <- c("Private details","Human-like","Less alone","Interactions","Less contact","Understood")
  titles <- c("All eligible AI users","Male respondents","Female respondents",
              paste("Ages",m4d_bands))
  for (panel in seq_along(titles)) {
    a <- if (panel>=4) m4d_bands[panel-3] else "All"
    g <- if (panel==2) "Male" else if (panel==3) "Female" else "All"
    z <- rates[rates$AgeGroup==a & rates$Gender==g,,drop=FALSE]
    key <- ifelse(z$Level=="Country",z$Country,ifelse(z$Level=="Region",z$Region,"All participants"))
    ii <- match(as.vector(outer(places,m4d_items,paste)),paste(key,z$Item))
    stopifnot(length(ii)==length(places)*length(m4d_items),!anyNA(ii))
    p <- matrix(z$Agree_pct[ii],ncol=6)
    n <- matrix(z$Valid_n[ii],ncol=6)
    num <- matrix(z$Eligible_n[ii],ncol=6)[,1]
    plot.new()
    plot.window(xlim=c(0,100),ylim=c(0,150))
    label(3.2,146.7,"ITHRA 2026    /    RELATIONAL DEPENDENCY    /    M4D",.91,"#176B72",2)
    label(96.7,146.7,sprintf("%02d     /     %02d",panel,length(titles)),.93,secondary,2,1)
    label(3.2,142.9,titles[panel],1.98,ink,2)
    label(3.2,139.8,"Unweighted item agreement (%). Overall and regional rates pool valid responses.",1.02,secondary)
    # Identical linear 0 to 100% scale on every page.
    lx <- seq(68,96.5,length.out=102)
    rect(lx[-102],142.7,lx[-1]+.02,144.0,col=ramp,border=NA)
    label(c(68,75.125,82.25,89.375,96.5),141.55,c("0","25","50","75","100%"),.84,secondary,1,.5)
    segments(3.2,137.8,96.7,137.8,col="#B9CED4")
    label(3.2,135.4,"Geography",.98,ink,2)
    label(35.5,135.4,"Eligible n",.92,ink,2,1)
    label(mid,136.1,m4d_items,1.05,ink,2,.5)
    label(mid,134.46,labels,.84,secondary,1,.5)
    label(3.2,129.3,"REGIONS   /   POOLED RESPONDENTS",.85,"#176B72",2)
    label(3.2,113.5,"COUNTRIES   /   ORDERED BY MEAN AGREEMENT IN THE FULL ELIGIBLE SAMPLE",.85,"#176B72",2)
    for (i in seq_along(ys)) {
      y <- ys[i]
      if (i==1L || i%%2==0L) rect(3.1,y-.92,36.9,y+.92,col=if(i==1) "#DDEBF1" else "#F1F5F7",border=NA)
      if (i>=first_country) label(3.38,y,sprintf("%02d",ranks$Rank_global[i-first_country+1L]),.8,secondary)
      name <- if (startsWith(places[i],"Middle East,")) "MENAAP" else places[i]
      label(if (i>=first_country) 6.55 else 3.4,y,name,if(i==1) 1.0 else .89,ink,if(i==1) 2 else 1)
      label(35.5,y,formatC(num[i],format="d",big.mark=","),.87,secondary,1,1)
      clr <- ifelse(n[i,]>=30,col4(p[i,]),ifelse(n[i,]>0,"#E8ECEF","#F7F8F8"))
      rect(mid-w*.493,y-.92,mid+w*.493,y+.92,col=clr,border=NA)
      txt <- ifelse(n[i,]==0,"-",ifelse(n[i,]<30,"<30",sprintf("%.1f",p[i,])))
      label(mid,y,txt,.90,ifelse(n[i,]>=30 & p[i,]>=63,"white",ifelse(n[i,]<30,secondary,ink)),
            if (i==1) 2 else 1,.5)
    }
    segments(3.2,11.8,96.7,11.8,col="#B9CED4")
    label(3.2,10.05,"Reading the percentages",.96,ink,2)
    label(3.2,8.20,"Agreement combines strongly and somewhat agree. Eligible n counts people. Each percentage excludes DK for that item.",.9,secondary)
    label(3.2,6.46,"A dash means no valid answers. Cells with 1 to 29 valid answers show <30. The CSV files retain the counts and rates.",.9,secondary)
    label(3.2,4.72,"MENAAP denotes Middle East, North Africa, Afghanistan & Pakistan. Afghanistan was outside the survey.",.9,secondary)
    label(3.2,2.98,"The country order follows the mean across six item percentages for eligible AI users aged 18 to 84.",.9,secondary)
  }
  invisible(path)
}
