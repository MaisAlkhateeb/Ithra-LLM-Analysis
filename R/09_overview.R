# Private front matter for the combined results.
source("R/common.R")
local({
  loadtab <- function(tab) csv_in(outpath(paste0(tab,".csv")))
  p <- loadtab("M4D/prevalence_overall")
  e <- loadtab("M4A/eligibility_by_country")[1,]
  rel <- loadtab("M4E/reliability")
  rr <- subset(loadtab("M4F/R9_R12_pooled_and_REML"), Method=="Polychoric")
  paired <- loadtab("M4D/paired_overall")
  stopifnot(identical(p$Item,items),sum(p$Valid_n)==193488,sum(p$DK_n)==3234,
            all(p$Agree_n<=p$Valid_n),all(p$Valid_n+p$DK_n==e$Eligible),
            e$Eligible==32787,e$Complete==30075,e$Partial==2712,
            e$Eligible==rel$Eligible,e$Complete==rel$Complete,nrow(rr)==1,
            nrow(paired)==1,paired$N==e$Eligible,paired$Countries_present==50)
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
  tx(32,99,"AI users aged 18 to 84 qualified if they gave a substantive answer to at least four of the six adapted items.",12,muted)
  fill(32,124,799,66,"#E8F3F2")
  for(i in 1:4) {
    xx <- 48+198*(i-1)
    tx(xx,147,fmt(c(e$Start,e$Eligible,e$Complete,e$Partial)[i]),19,accent,TRUE)
    tx(xx,172,c("Survey respondents","Eligible participants","Six valid ratings","One or two DK answers")[i],11,ink)
  }
  tx(32,217,"Item agreement, unweighted and pooled across respondents",15,ink,TRUE)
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
  tx(32,439,"Agreement includes somewhat and strongly agree. Each item excludes its own don't know (DK) responses. Item labels are abbreviated.",10,muted)
  tx(32,467,"Agreement on at least four items across 50 countries",15,ink,TRUE)
  tx(32,489,sprintf("Country averages were %.1f%% unweighted and %.1f%% weighted for agreement, and %.1f%% and %.1f%% for strong agreement, respectively.",
                    paired$Agree_unweighted_pct,paired$Agree_weighted_pct,paired$Strong_unweighted_pct,paired$Strong_weighted_pct),11)
  tx(32,506,"Each country contributes equally. Weights apply within countries. DK adds no endorsement. These thresholds are descriptive.",10,muted)
  tx(32,531,sprintf("Among %s complete cases, raw alpha was %.3f and ordinal omega was %.3f.",fmt(rel$Complete),rel$Raw_alpha,rel$Latent_omega),11)
  tx(32,548,sprintf("The R9 and R12 polychoric correlation was %.3f when pooling respondents and %.3f when combining country estimates.",rr$Pooled_respondents,rr$Country_REML),11)
  if(file.exists(outpath("M4H/predictive_summary.csv"))) {
    pp <- loadtab("M4H/predictive_summary")
    cells <- loadtab("M4H/predictive_cells")
    counts <- aggregate(cbind(valid_n,observed_n)~item,cells,sum)
    counts <- counts[match(items,counts$item),]
    if (!isTRUE(all(counts$valid_n==p$Valid_n & counts$observed_n==p$Agree_n)))
      stop("Predictive results do not match the current cohort. Refit the Bayesian model and rerun posterior.")
    fill(32,563,799,42,"#FDF1EB")
    tx(44,576,sprintf("Exploratory model     %s of %s observed country-item counts fell outside the 95%% predictive intervals.",fmt(pp$cells_outside),fmt(pp$cells)),11,amber,TRUE)
    tx(44,592,"The model allows one shared shift per country. Use observed percentages for descriptive country comparisons.",10,ink)
  }
  tx(32,621,"Figures A and B show the same item rates in different orders. Cross-country comparisons require evidence of measurement equivalence.",10,muted)
})
