# Private front matter for the combined results.
source("R/common.R")
local({
  loadtab <- function(tab) csv_in(outpath(paste0(tab,".csv")))
  p <- loadtab("M4D/prevalence_overall")
  e <- loadtab("M4A/eligibility_by_country")[1,]
  rel <- loadtab("M4E/reliability")
  rr <- loadtab("M4F/R9_R12_pooled_and_REML")[1,]
  ci <- loadtab("M4H/observed_bounds")
  stopifnot(all(p$Item==items),sum(p$Valid_n)==194269,all(p$Agree_n<=p$Valid_n),
            all(p$Valid_n+p$DK_n==e$Eligible),e$Eligible==33102,e$Complete==rel$Complete)
  ink <- "#14344C"; muted <- "#445F71"; accent <- "#066F70"; amber <- "#94442B"
  fmt <- function(n) formatC(as.integer(n),format="d",big.mark=",")
  tx <- function(x,y,t,size=11,c=ink,b=FALSE,a=0)
    text(x,648-y,t,cex=size/10,col=c,adj=c(a,.5),font=if (b) 2 else 1)
  fill <- function(x,y,w,h,c) rect(x,648-y-h,x+w,648-y,col=c,border=NA)
  pdf(outpath("Overview.pdf"),width=12,height=9,pointsize=10,family="Helvetica",
      title="Ithra 2026 | Relational AI use across 50 countries",useDingbats=FALSE)
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i")
  plot.new()
  plot.window(c(0,864),c(0,648))
  tx(32,28,"ITHRA    /    DIGITAL WELLBEING    /    2026",10,accent,TRUE)
  tx(830,28,"PRIVATE    /    RESEARCH TEAM",10,muted,TRUE,1)
  tx(32,68,"Relational AI use across 50 countries",26,ink,TRUE)
  tx(32,99,"Agreement with six adapted items among prior AI users aged 18 to 85. Each percentage uses the valid answers for that item.",12,muted)
  fill(32,124,799,66,"#E8F3F2")
  for(i in 1:4) {
    xx <- 48+198*(i-1)
    tx(xx,147,fmt(c(e$Start,e$Eligible,e$Complete,e$Partial)[i]),19,accent,TRUE)
    tx(xx,172,c("Survey respondents","Eligible participants","Six valid ratings","One to five DK answers")[i],11,ink)
  }
  tx(32,217,"What participants agreed with",15,ink,TRUE)
  fill(32,235,799,27,ink)
  tx(44,248,"Item",10,"white",TRUE)
  for(j in 1:4) tx(c(491,587,683,815)[j],248,c("Agreed","Valid","DK","Agreement")[j],10,"white",TRUE,1)
  desc <- c("I share intimate details","I interact with AI as I would with a person","AI helps me feel less alone",
            "AI improves my real-world interactions","I have less need to talk to other people","AI understands my feelings and experiences")
  for (i in seq_len(nrow(p))) {
    y <- 276+27*(i-1)
    fill(32,y-14,799,27,if(i%%2) "#F0F5F8" else "#FFFFFF")
    tx(44,y,items[i],11,accent,TRUE); tx(82,y,desc[i],11)
    for(j in 1:3) tx(c(491,587,683)[j],y,fmt(p[i,c("Agree_n","Valid_n","DK_n")[j]]),11,ink,FALSE,1)
    tx(815,y,sprintf("%.2f%%",p$Agree_pct[i]),12,accent,TRUE,1)
  }
  tx(32,441,"Item labels are shortened. Agreement combines strongly and somewhat agree. DK means don't know. All primary estimates are unweighted.",10,muted)
  tx(32,472,"How to interpret the estimates",15,ink,TRUE)
  tx(32,498,sprintf("Internal consistency among %s complete cases was %.3f for raw alpha and %.3f for ordinal omega.",fmt(rel$Complete),rel$Raw_alpha,rel$Latent_omega),11)
  tx(32,518,sprintf("R9 and R12 correlated at %.3f when pooled and %.3f when combining country correlations. Country equivalence remains unconfirmed.",rr$Pooled_respondents,rr$Country_REML),11)
  if(file.exists(outpath("M4H/predictive_summary.csv"))) {
    pp <- loadtab("M4H/predictive_summary")
    fill(32,539,799,50,"#FDF1EB")
    tx(44,555,sprintf("Exploratory model     %s of %s observed country-item counts fell outside the 95%% predictive intervals.",fmt(pp$cells_outside),fmt(pp$cells)),11,amber,TRUE)
    tx(44,574,"The model allows only one shared shift per country. Use the observed percentages for descriptive country comparisons.",10,ink)
  }
  tx(32,614,"Figures A and B show the same percentages in different orders. Earlier studies measure different outcomes and populations.",10,muted)
})
