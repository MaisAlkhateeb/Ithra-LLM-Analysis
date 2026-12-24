# M4D presentation tables and manuscript figures. Run after R/04_prevalence.R.
# Only unweighted, observed-response tables enter these figures.
source("R/common.R")
source("R/04_helpers.R")
make_figures <- function() {
  read4 <- function(f) csv_in(outpath(paste0("M4D/",f,".csv")))
  a <- read4("agreement")
  b <- read4("agreement_by_age_gender")
  r <- read4("country_ranks")
  total <- a[a$Level=="Overall",]
  cty <- a[a$Level=="Country",]
  reg <- a[a$Level=="Region",]
  age <- b[b$Level=="Overall" & b$Gender=="All",]
  sex <- b[b$Level=="Overall" & b$AgeGroup=="All",]
  stopifnot(sum(total$Valid_n)==193488L, sum(total$DK_n)==3234L)
  tables <- list(overall=total,country=cty,region=reg,age=age,gender=sex)
  stopifnot(all(vapply(tables,nrow,integer(1))==c(6,300,42,36,12)),nrow(r)==50)
  for (what in names(tables)) {
    z <- tables[[what]]
    sums <- aggregate(cbind(Agree_n,Valid_n,Eligible_n)~Item,z,sum)
    ii <- match(total$Item,sums$Item)
    stopifnot(all(sums$Eligible_n==32787),all(sums$Agree_n[ii]==total$Agree_n),
              all(sums$Valid_n[ii]==total$Valid_n))
    z$Proportion <- z$Agree_pct/100
    z$Basis <- if (what=="country") "Unweighted valid responses within country" else "Pooled unweighted valid responses"
    write_out(z,paste0("M4D/prevalence_",what,".csv"))
  }
  ink <- "#122F44"; accent <- "#126B72"; grey <- "#425C71"
  pal <- colorRampPalette(c("#F8FBFD","#D8EEF1","#96D5D1","#449DA0","#1D576D","#0D344F"))(101)
  draw <- function(path,width,height) {
    pdf(outpath(paste0("M4D/",path,".pdf")),width=width,height=height,
        family="Helvetica",pointsize=10,useDingbats=FALSE,title=path)
    par(mar=rep(0,4),xaxs="i",yaxs="i")
    plot.new()
    plot.window(c(0,100),c(0,100))
  }
  tx <- function(x,y,s,size=1,col=ink,bold=FALSE,adj=0)
    text(x,y,s,cex=size,col=col,font=if (bold) 2 else 1,adj=c(adj,.5))
  fmt <- function(n) formatC(n,format="d",big.mark=",")
  chip <- function(x,y,v,w,h,sz=.94,emph=FALSE) {
    rect(x-w/2,y-h/2,x+w/2,y+h/2,col=pal[round(v)+1L],border=NA)
    tx(x,y,sprintf("%.1f",v),sz,ifelse(v>=63,"white",ink),emph,.5)
  }
  key <- function(y,x=73) {
    k <- seq(x,96.5,length.out=102)
    rect(k[-102],y,k[-1]+.01,y+1.0,col=pal,border=NA)
    tx(seq(x,96.5,length.out=5),y-1.08,c("0","25","50","75","100%"),.83,grey,FALSE,.5)
  }
  short <- c("Private details","Human-like","Less alone","Interactions","Less contact","Understood")
  regions_order <- unique(as.character(regions$Region))
  stopifnot(length(regions_order)==7L, all(regions_order %in% reg$Region))
  short_region <- function(s) ifelse(startsWith(s,"Middle East,"),"MENAAP",s)
  for (by_region in c(FALSE,TRUE)) {
    draw(if (by_region) "Figure_B_countries_by_region" else "Figure_A_global_ranking",
         10,if (by_region) 15.1 else 13.5)
    tx(3,97.8,paste0("FIGURE ",if(by_region) "B" else "A","    /    ITHRA 2026    /    RELATIONAL DEPENDENCY"),.98,accent,TRUE)
    tx(3,95.0,if(by_region) "Unweighted item agreement in seven regions" else
             "Unweighted item agreement across 50 countries",1.73,ink,TRUE)
    key(95,76)
    tx(3,92.7,if(by_region) "Regional estimates pool participants with valid answers. Countries are ranked within their World Bank FY2027 region." else
        "Countries are ranked by the arithmetic mean of their six item percentages. Rank 1 has the highest mean.",1.02,grey)
    segments(3,91.3,97,91.3,col="#BAD0D9")
    tx(3,89.7,"Rank",.86,grey,TRUE)
    tx(8.1,89.7,if(by_region) "Region or country" else "Country",.97,ink,TRUE)
    tx(35.9,89.7,"Eligible n",.87,ink,TRUE,1)
    xx <- seq(41.2,92.8,length.out=7)
    tx(xx,90.1,c(m4d_items,"Mean"),1,ink,TRUE,.5)
    tx(xx,88.9,c(short,"Six items"),.82,grey,FALSE,.5)
    nr <- nrow(r) + if(by_region) length(regions_order) else 0L
    dy <- 79.5/nr
    row <- 0
    draw_row <- function(rank,label,nn,p,subtotal=FALSE) {
      row <<- row+1
      yy <- 87.9-(row-.5)*dy
      rect(3,yy-.485*dy,36.8,yy+.485*dy,border=NA,
           col=if (subtotal) "#D7E8F1" else if (row%%2==1) "#EFF4F7" else "white")
      if (!subtotal) tx(3.3,yy,sprintf("%02d",rank),.89,grey)
      tx(if(subtotal) 3.5 else 8.1,yy,label,.94,ink,subtotal)
      tx(35.9,yy,fmt(nn),.91,grey,subtotal,1)
      chip(xx[1:6],yy,p,8.48,.964*dy,.94,subtotal)
      chip(xx[7],yy,mean(p),8.22,.964*dy,.96,TRUE)
    }
    r <- r[order(r$Rank_global),]
    for (loc in if(by_region) regions_order else "All") {
      ii <- seq_len(nrow(r))
      if (by_region) {
        ix <- reg[reg$Region==loc,]
        draw_row(NA,short_region(loc),ix$Eligible_n[1],ix$Agree_pct[match(m4d_items,ix$Item)],TRUE)
        ii <- which(r$Region==loc)
      }
      for (j in ii)
        draw_row(if(by_region) r$Rank_region[j] else r$Rank_global[j],r$Country[j],r$Eligible_n[j],
                 as.numeric(r[j,paste0("Agree_pct_",m4d_items)]))
    }
    stopifnot(row==nr)
    segments(3,7.7,97,7.7,col="#BAD0D9")
    tx(3,6.42,"Denominators and interpretation",1,ink,TRUE)
    tx(3,5.03,"Each cell shows the percentage agreeing strongly or somewhat among valid answers to that item. DK is excluded item by item.",.96,grey)
    tx(3,3.68,"Eligible n includes people with four to six substantive ratings. The mean gives each item equal influence.",.96,grey)
    tx(3,2.33,if(by_region) "MENAAP denotes Middle East, North Africa, Afghanistan & Pakistan. Afghanistan was outside the survey." else
        "Rankings are descriptive. Differences in item interpretation may affect comparisons across countries.",.96,grey)
    dev.off()
  }
  draw("Figure_1_item_agreement",10,5.4)
  tx(3.5,94,"FIGURE 1    /    ITHRA 2026    /    32,787 ELIGIBLE AI USERS",.94,accent,TRUE)
  tx(3.5,86.5,"Pooled unweighted agreement with the six relational items",1.67,ink,TRUE)
  tx(3.5,80,"Each bar combines strongly and somewhat agree. The denominator includes valid ratings on that item.",1.04,grey)
  tx(3.5,71.5,"Item and abbreviated wording",.96,ink,TRUE)
  tx(96.5,71.5,"Agree / valid",.96,ink,TRUE,1)
  xx <- seq(39,80,length.out=5)
  tx(xx,71.5,paste0(seq(0,100,25),"%"),.9,grey,FALSE,.5)
  segments(xx,17,xx,68,col="#BDD3DC")
  long <- c("Share intimate details","Interact as with a real person","Feel less alone",
            "Improve real-world interactions","Need less human contact","Feel understood")
  for (j in 1:6) {
    yy <- 63.5-(j-1)*8.5
    tx(3.5,yy,m4d_items[j],1.01,ink,TRUE)
    tx(8,yy,long[j],1.00,ink)
    end <- 39+.41*total$Agree_pct[j]
    rect(39,yy-2.37,end,yy+2.37,border=NA,col=accent)
    tx(end+1.05,yy,sprintf("%.1f%%",total$Agree_pct[j]),1,ink,TRUE)
    tx(96.5,yy,paste(fmt(total$Agree_n[j]),fmt(total$Valid_n[j]),sep=" / "),1,ink,FALSE,1)
  }
  segments(3.5,14.4,96.5,14.4,col="#BDD3DC")
  tx(3.5,9,"Across the six items, 193,488 of 196,722 possible ratings were valid. A total of 3,234 ratings were marked 'Don't know'.",.99,grey)
  tx(3.5,4.8,"Percentages describe the study sample. They do not measure a clinical diagnosis.",.99,grey)
  dev.off()
  draw("Agreement_by_region_age_gender",10.8,12.6)
  tx(3,97.4,"ITHRA 2026    /    OBSERVED RESPONSES    /    32,787 ELIGIBLE AI USERS",.93,accent,TRUE)
  tx(3,94.0,"Pooled agreement by region, age and gender",1.89,ink,TRUE)
  key(94)
  tx(3,91.35,"Each cell gives an unweighted percentage and the number agreeing strongly or somewhat divided by valid responses.",1.01,grey)
  xx <- seq(35,91.35,length.out=6)
  tx(3,87.8,"Group",1.01,ink,TRUE)
  tx(28.5,87.8,"Eligible n",.96,grey,TRUE,1)
  tx(xx,88.4,m4d_items,1.02,ink,TRUE,.5)
  tx(xx,86.8,short,.89,grey,FALSE,.5)
  yy <- 85.1
  for (block in c("region","age","gender")) {
    levels4 <- switch(block,region=regions_order,age=m4d_bands,gender=m4d_genders)
    title <- switch(block,region="REGION",age="AGE IN YEARS",gender="GENDER")
    tx(3,yy,title,.92,accent,TRUE)
    yy <- yy-2.9
    z <- tables[[block]]
    for (name in levels4) {
      ix <- switch(block,region=z$Region==name,age=z$AgeGroup==name,gender=z$Gender==name)
      s <- z[ix,]
      s <- s[match(m4d_items,s$Item),]
      tx(3,yy,short_region(name),.98,ink)
      tx(28.5,yy,fmt(s$Eligible_n[1]),.99,grey,FALSE,1)
      v <- s$Agree_pct
      rect(xx-5.56,yy-1.70,xx+5.56,yy+1.70,col=pal[round(v)+1L],border=NA)
      cc <- ifelse(v>=63,"white",ink)
      tx(xx,yy+.64,sprintf("%.1f%%",v),1.01,cc,TRUE,.5)
      tx(xx,yy-.73,paste(fmt(s$Agree_n),fmt(s$Valid_n),sep=" / "),.84,cc,FALSE,.5)
      yy <- yy-3.68
    }
    yy <- yy-.35
  }
  segments(3,16.9,97,16.9,col="#B7D0D9")
  tx(3,14.8,"How to read the groups",1.05,ink,TRUE)
  tx(3,12.6,"Each block partitions the same eligible sample. Region estimates pool respondents from all countries within the region.",.98,grey)
  tx(3,10.5,"Eligible n includes respondents with up to two DK responses. Each denominator excludes DK for that item only.",.98,grey)
  tx(3,8.4,"Ages 18 to 84 are grouped by reported years. MENAAP denotes Middle East, North Africa, Afghanistan & Pakistan.",.98,grey)
  tx(3,6.3,"The percentages are descriptive and unadjusted for country, age and gender. The CSV tables retain the exact counts.",.98,grey)
  dev.off()
}
make_figures()
