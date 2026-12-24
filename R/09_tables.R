# Regenerate the manuscript tables from CSVs. The model page is optional.
source("R/common.R")
local({
  rd <- function(where) {
    file <- outpath(paste0(where,".csv"))
    if (!file.exists(file)) stop("Generate ", file, " before rendering the tables.")
    csv_in(file)
  }
  D <- function(f) rd(paste0("M4D/",f))
  Ftab <- function(f) rd(paste0("M4F/",f))
  main <- D("Table1_by_region_country")
  ov <- D("prevalence_overall")
  n <- main$Total_N[1]
  is_area <- main$Level=="Region"
  is_country <- main$Level=="Country"
  stopifnot(n==32787, main$Level[1]=="Overall", sum(is_country)==50, sum(is_area)==7,
            nrow(main)==1+sum(is_area)+sum(is_country),
            setequal(main$Region[is_area], regions$Region), setequal(main$Country[is_country],regions$Country),
            sum(main$Total_N[is_area])==n, sum(main$Total_N[is_country])==n,
            identical(ov$Item,items),all(ov$Valid_n+ov$DK_n==n),sum(ov$DK_n)==3234)
  # Keep the World Bank label in the CSV. Abbreviate only on narrow PDF pages.
  region_label <- function(x) sub("Middle East, North Africa, Afghanistan & Pakistan",
                                  "MENA, Afghanistan & Pakistan",x,fixed=TRUE)
  int <- function(v) formatC(as.integer(v),format="d",big.mark=",")
  f <- function(v,k=2) sprintf(paste0("%.",k,"f"),v)
  p <- function(v) ifelse(v<.001,"<.001",f(v,3))
  ratio <- function(a,b) paste0(int(a)," / ",int(b))
  names6 <- c("R7   Share intimate details","R8   Humanlike interaction","R9   Feel less alone",
              "R10   Better offline interactions","R11   Less need for human contact","R12   Feel understood")
  ink <- "#18384E"; teal <- "#006E71"; gray <- "#506775"
  draw <- function() {
    pdf(outpath("Tables.pdf"),width=12,height=9,useDingbats=FALSE,pointsize=10,
        title="Ithra 2026 | Results tables for the six relational AI items")
    on.exit(dev.off())
    par(mar=rep(0,4),family="Helvetica",xaxs="i",yaxs="i")
    label <- function(x,y,s,size=10,bold=FALSE,color=ink,align=0)
      text(x,648-y,s,cex=size/10,adj=c(align,.5),font=if(bold)2 else 1,col=color)
    page <- function(k,title,cap) {
      plot.new()
      plot.window(c(0,864),c(0,648))
      label(28,27,"ITHRA    /    DIGITAL WELLBEING 2026                                     RELATIONAL AI USE",9,TRUE,teal)
      label(836,27,k,9,TRUE,teal,1)
      label(28,55,title,21,TRUE)
      label(28,78,cap,11,FALSE,gray)
      segments(28,32,836,32,col="#C6DADD")
      label(28,630,"Observed responses   /   Unweighted",9,FALSE,gray)
      label(836,630,"Research team copy",9,FALSE,gray,1)
    }
    subhead <- function(y,s) label(28,y,s,12,TRUE,teal)
    note <- function(y,s) label(28,y,s,9.5,FALSE,gray)
    tab <- function(top,headers,values,widths,height=17,size=10,accent=NULL) {
      m <- as.matrix(values)
      stopifnot(length(headers)==ncol(m),length(widths)==ncol(m),top + (1+nrow(m))*height <= 614)
      w <- 808*widths/sum(widths)
      x <- c(28,28+cumsum(w))
      for(i in 0:nrow(m)){
        y <- top+i*height
        highlight <- i %in% accent
        fill <- if(i==0) ink else if(highlight) "#D9EFEC" else if(i%%2) "#F0F5F7" else "#FFFFFF"
        rect(28,648-y,836,648-y-height,col=fill,border=NA)
        v <- if(i==0) headers else m[i,]
        bold <- i==0 || highlight
        col <- if(i==0) "white" else if(highlight) teal else ink
        for(j in seq_along(v)){
          pixels <- strwidth(v[j],font=if(bold)2 else 1,cex=size/10)
          z <- size * min(1,(w[j]-10)/max(1,pixels))
          label(if(j==1) x[1]+5 else x[j+1]-5, y+height/2, v[j],z,bold,col,as.numeric(j!=1))
        }
      }
    }
    # Keep all countries with their region, even when the last page has fewer rows.
    breaks <- which(is_area)[-1]-1L
    last <- breaks[which.min(abs(breaks-nrow(main)/2))]
    pages <- list(seq_len(last), seq.int(last+1L,nrow(main)))
    # The full-file age dictionary also covers people outside this cohort.
    bands <- unique(ages(18:84))
    band_cols <- paste0("Age",sub("-","_",bands,fixed=TRUE))
    pctcols <- paste0(c("Male","Female",band_cols,"Primary_lower","Secondary","Tertiary",
                        "Advanced_tertiary","Prefer_not_to_say"),"_pct")
    stopifnot(all(pctcols %in% names(main)))
    for(part in seq_along(pages)) {
      b <- main[pages[[part]],]
      stopifnot(b$Level[1]!="Country")
      page(paste0("TABLE 1     /     ",part," OF ",length(pages)),"Demographic characteristics by region and country",
        "AI users aged 18 to 84 with at least four valid ratings. Regional rows pool respondents in the World Bank FY2027 regions.")
      txt <- ifelse(b$Level=="Country",paste0("   ",b$Country),ifelse(b$Level=="Overall","All eligible participants",region_label(b$Region)))
      pc <- sapply(b[pctcols],function(q) ifelse(q>0 & q<.05,"<0.1",f(q,1)))
      tab(96,c("Region and country","Eligible","Male","Female","Mean age","SD",bands,"Primary","Secondary","Tertiary","Advanced","Declined"),
          cbind(txt,int(b$Total_N),pc[,1:2],f(b$Age_mean,1),f(b$Age_SD_population,1),pc[,-(1:2)]),
          c(153,44,36,42,49,31,rep(37,length(bands)),43,55,43,51,47),
          min(16,466/(1+nrow(b))),9.1,which(b$Level!="Country"))
      note(578,"Gender, age groups and education are row percentages. Mean age and population SD are in years. MENA denotes the Middle East and North Africa.")
      note(595,"Primary includes lower education. Advanced refers to advanced tertiary education. Declined records a preference not to state education.")
    }

    page("TABLES 2-4","Item agreement and complete-case sensitivity",
         "Item percentages use valid answers. Tables 3 and 4 restrict the analysis to the 30,075 people who answered all six items.")
    subhead(106,"Table 2    Agreement on each of the six adapted statements")
    tab(119,c("Statement, abbreviated","Eligible","Don't know","Valid","Somewhat","Strongly","Agree, n","Agree, %"),
        cbind(names6,int(ov$Eligible_n),int(ov$DK_n),int(ov$Valid_n),int(ov$Somewhat_agree_n),
              int(ov$Strongly_agree_n),int(ov$Agree_n),f(ov$Agree_pct)),
        c(223,71,86,76,88,78,79,80),16.2)
    subhead(253,"Table 3    Agreement on at least the specified number of items")
    t <- D("Table_03_thresholds")
    stopifnot(all(t$Complete_n==30075),identical(as.integer(t$At_least_items),1:6))
    tab(266,c("Threshold","Complete cases","Met threshold","Percentage"),
        cbind(paste("At least",t$At_least_items,"of 6"),int(t$Complete_n),int(t$People_n),f(t$People_pct)),
        c(230,130,130,130),16,10,which(t$At_least_items==4))
    subhead(399,"Table 4    Five highest and five lowest country rates for agreement on at least five items")
    h <- D("Table_04_high_and_low")
    tab(412,c("Country","Rank","Region","Complete cases","Met threshold","Percentage"),
        cbind(h$Country,h$Rank,region_label(h$Region),int(h$Complete_n),int(h$People_n),f(h$People_pct)),
        c(150,60,210,112,113,112),15.8,10)
    note(601,"The highlighted row uses the four-of-six rule in complete cases. Table 4 explores a stricter rule. Neither is a validated diagnostic threshold.")

    page("TABLE 4B","Agreement and complete scores by region",
         "The upper table shows agreement as a percentage of valid ratings. The lower table uses only participants with all six ratings.")
    b <- D("Table_04b_regional")
    stopifnot(nrow(b)==sum(is_area)+1L, b$Eligible_n[1]==n, b$Complete_n[1]==30075)
    stopifnot(all(b$Minimum>=1),all(b$Maximum<=4))
    b$Region <- region_label(b$Region)
    b$Region[1] <- "All countries"
    subhead(110,"Item agreement by region")
    tab(124,c("Region","Eligible",items,"Mean %"),
        cbind(b$Region,int(b$Eligible_n),sapply(b[items],f),f(b$Mean_of_six_pct)),c(205,76,rep(65,6),80),18,10,1)
    note(337,"Mean % averages the six item percentages. Regional estimates here pool respondents. The paired comparison averages country percentages equally.")
    subhead(363,"Complete-case sensitivity using scores and agreement on at least five items")
    tab(377,c("Region","Complete","Mean score","Sample SD","Median","Range","5 or 6, n","5 or 6, %"),
        cbind(b$Region,int(b$Complete_n),f(b$Mean),f(b$SD_sample),f(b$Median),
              paste0(f(b$Minimum),"-",f(b$Maximum)),int(b$At_least_5_n),f(b$At_least_5_pct)),
        c(205,80,82,82,71,72,80,80),18,10,1)
    note(594,"In this sensitivity analysis, each score is the mean of six completed ratings (1 to 4). Higher scores reflect stronger agreement.")

    page("TABLE 4C","Item denominators by region, age and gender",
         "Each cell gives the number agreeing divided by the number of valid responses, with the percentage underneath.")
    stacked <- function(key,attr) {
      a <- D(paste0("prevalence_",key))
      q <- a[a$Item==items[1],]
      stopifnot(!anyDuplicated(q[[attr]]),sum(q$Eligible_n)==n)
      if(key=="age") stopifnot(setequal(q[[attr]],bands))
      mat <- sapply(items,function(z) {
        y <- a[a$Item==z,]
        stopifnot(identical(q[[attr]],y[[attr]]), all(y$Eligible_n==q$Eligible_n),
                  sum(y$Valid_n)==ov$Valid_n[ov$Item==z])
        paste0(ratio(y$Agree_n,y$Valid_n),"\n",f(y$Agree_pct,1),"%")
      })
      cbind(region_label(q[[attr]]),int(q$Eligible_n),mat)
    }
    blocks <- list(Region=stacked("region","Region"),"Age, years"=stacked("age","AgeGroup"),
                   Gender=stacked("gender","Gender"))
    top <- 96
    gap <- 12
    height <- (590-top-gap*(length(blocks)-1))/sum(vapply(blocks,nrow,integer(1))+1)
    for (key in names(blocks)) {
      block <- blocks[[key]]
      tab(top,c(key,"Eligible",items),block,c(172,61,rep(96,6)),height,9.4)
      top <- top+(1+nrow(block))*height+gap
    }
    note(607,"Each item excludes its own don't know responses. Region, age and gender totals each cover the same eligible participants.")

    page("TABLES 5 AND 6","Response distributions and paired answers",
         "Each item has four substantive response categories. Percentages exclude respondents who selected don't know for the relevant item.")
    subhead(106,"Table 5    Distribution within each item, n (%)")
    pretty <- function(n,r) paste0(int(n)," (",f(r,1),"%)")
    cat4 <- c("Strongly disagree","Somewhat disagree","Somewhat agree","Strongly agree")
    mar <- Ftab("Table_05_item_marginals")
    cells <- sapply(1:4,function(k){
      q <- mar[mar$Score==k,]
      stopifnot(identical(q$Item,items))
      pretty(q$Count,q$Percent)
    })
    tab(119,c("Item","Valid",cat4),cbind(items,int(ov$Valid_n),cells),c(75,75,rep(145,4)),18)
    a <- Ftab("Table_06a_R8_R12_counts")
    b <- Ftab("Table_06b_R8_R12_percent")
    for(k in 1:2) {
      at <- c(272,432)[k]
      subhead(at,c("Table 6a    Paired responses to R8 and R12, n","Table 6b    Paired responses to R8 and R12, % of all valid pairs")[k])
      tab(at+14,c("R8 rows / R12 columns",cat4,"Total"),cbind(a[[1]],if(k==1)sapply(a[-1],int) else sapply(b[-1],f)),
          c(150,125,134,125,125,90),19,10,5)
    }
    note(583,"R8 concerns interaction as with a real person. R12 asks whether AI tools understand the respondent's feelings and experiences.")
    note(598,"The denominator for every percentage in Table 6b is the grand total in Table 6a. Rounding may affect the displayed sums.")

    page("TABLES 7 AND 8","Correlations between items",
         "Both matrices use respondents with valid answers on each item pair. Higher values indicate stronger positive association.")
    for(k in 1:2) {
      m <- Ftab(c("tetrachoric_matrix","polychoric_matrix")[k])
      at <- c(112,360)[k]
      subhead(at,c("Table 7    Tetrachoric correlations after grouping responses into agreement and disagreement",
                   "Table 8    Polychoric correlations using all four ordered responses")[k])
      tab(at+18,c("Item",items),cbind(names6,sapply(m[-1],f,k=3)),c(220,rep(87,6)),25,11)
    }
    note(581,"Each coefficient estimates the correlation of two underlying continuous responses under a bivariate normal model.")
    note(598,"The next table gives the number of paired responses, alternative correlations and uncertainty for each pair.")

    page("TABLE 9","Pairwise estimates and uncertainty",
         "Intervals and adjusted p values refer to the polychoric correlation. The other three coefficients show sensitivity to response coding.")
    a <- Ftab("Table_09_pair_methods")
    ci <- function(lo,hi,k=3) paste0("[",f(lo,k),", ",f(hi,k),"]")
    tab(106,c("Item pair","Valid pairs","Polychoric","95% interval","Tetrachoric","Pearson","Spearman","Holm p"),
        cbind(gsub("_"," / ",a$Pair),int(a$Valid),f(a$Polychoric,3),ci(a$Lower_95,a$Upper_95),
              f(a$Tetrachoric,3),f(a$Pearson,3),f(a$Spearman,3),p(a$Holm)),
        c(98,88,92,130,97,76,88,72),21,10,which(a$Pair=="R9_R12"))
    boot <- Ftab("country_bootstrap_pairs")
    draws <- unique(boot$Draws)
    countries <- unique(boot$Countries)
    stopifnot(length(draws)==1L,length(countries)==1L)
    note(459,sprintf("Percentile intervals use %s bootstrap samples of %d countries. Two-sided tests use the bootstrap standard error and %d degrees of freedom.",
                     int(draws),countries,countries-1L))
    note(476,"Holm adjustment covers 15 item pairs. The highlighted row compares feeling less alone with feeling understood.")
    subhead(504,"R9 and R12 across countries")
    r <- Ftab("R9_R12_pooled_and_REML")
    tab(518,c("Method","Paired","Pooled","Random effects","95% interval","95% prediction interval","I-squared %"),
        cbind(r$Method,int(r$Paired),f(r$Pooled_respondents,3),f(r$Country_REML,3),ci(r$RE_lower_95,r$RE_upper_95),
              ci(r$Prediction_lower_95,r$Prediction_upper_95),f(r$I2_pct,1)),c(105,80,75,107,115,150,90),20)
    note(597,"Pooled estimates combine respondents. Random effects combine country estimates and allow the association to vary by country.")

    page("TABLES 10 AND 11","How strongly does each item relate to the others?",
         "For each item, compare its five correlations with the ten remaining correlations. A negative difference means weaker association.")
    for(k in 1:2) {
      a <- Ftab(c("Table_10_ordinal_integration","Table_11_binary_integration")[k])
      at <- c(111,338)[k]
      subhead(at,c("Table 10    Four ordered categories per item","Table 11    Agreement versus disagreement")[k])
      tab(at+14,c("Item","Mean of 5","Mean of 10","Difference","95% interval","Draws","Tail hits","Tail p","Holm p"),
          cbind(a$Item,f(a$Mean_5,3),f(a$Mean_10,3),f(a$Difference,3),ci(a$Boot_low,a$Boot_high),int(a$Draws),
                int(a$Hits),f(a$MC_p,4),f(a$MC_Holm,4)),
          c(60,85,86,94,142,75,75,71,74),22,10,which(a$Item=="R11"))
    }
    note(531,"Intervals use the country bootstrap. Tail probabilities come from a different calculation that samples five of the 15 correlations at random.")
    note(548,"The lower-tail probability is (hits + 1) / (draws + 1). Holm adjustment covers the six items within each table.")
    note(565,"Several correlations share an item. Treat the random-subset comparison as descriptive because those correlations are dependent.")

    if (file.exists(outpath("M4H/predictive_summary.csv")) && file.exists(outpath("M4G/posterior_items.csv"))) {
      d <- rd("M4H/parameter_diagnostics")
      m <- rd("M4G/posterior_items")
      h <- rd("M4H/chain_diagnostics")
      pp <- rd("M4H/predictive_summary")
      page("TABLES 12-14","Exploratory model estimates and predictive fit",
        sprintf("%s of %s country-item counts fell outside their 95%% predictive intervals. Use observed percentages for descriptive reporting.",
                pp$cells_outside,pp$cells))
      subhead(106,"Table 12    Agreement odds relative to R7, conditional on the same country effect")
      tab(120,c("Item","Mean odds ratio","Posterior SD","95% credible interval"),
        cbind(names6,f(m$OR_vs_R7_mean,3),f(m$OR_vs_R7_sd,3),ci(m$OR_vs_R7_low,m$OR_vs_R7_high)),
        c(250,145,145,175),17)
      subhead(260,"Table 13    Agreement probabilities at a country random intercept of zero")
      tab(274,c("Item","Observed %","Model mean %","95% credible interval, %","First rank probability"),
        cbind(names6,f(ov$Agree_pct),f(100*m$probability_u0_mean),ci(100*m$probability_u0_low,100*m$probability_u0_high,2),f(m$rank_1,3)),
        c(221,101,112,150,142),17)
      note(407,"Observed percentages pool respondents across countries. Model means condition on a specific intercept. First rank refers to the highest probability.")
      subhead(432,"Table 14    Between-country variation and sampling checks")
      q <- d[d$parameter %in% c("sigma","ICC"),]
      tab(446,c("Parameter","Posterior mean","Posterior SD","95% credible interval","Split R-hat","Effective draws"),
          cbind(c("Country SD, log odds","Latent intraclass correlation"),f(q$mean,3),f(q$sd,3),ci(q$low,q$high),f(q$split_rhat,4),int(round(q$ess))),
          c(192,119,110,142,95,118),21)
      note(528,sprintf("%d chains, %s retained draws. Across parameters, maximum split R-hat was %.4f and minimum effective sample size was %s.",
                       nrow(h),int(sum(h$kept)),max(d$split_rhat),int(round(min(d$ess)))))
      note(546,"The model allows each country one common shift across all six items and assumes conditional independence of respondents' repeated answers.")
      note(564,"Good chain mixing cannot establish predictive adequacy. Country-specific item effects and within-person dependence warrant further study.")
    }
  }
  draw()
})
