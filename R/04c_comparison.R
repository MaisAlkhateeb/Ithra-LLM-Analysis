# Current study and three earlier figures. Only the 2026 survey supplies case-level data.
source("R/common.R")
read4 <- function(s) csv_in(outpath(paste0("M4D/",s,".csv")))
r <- read4("country_ranks")
a <- read4("agreement")
hi <- subset(read4("all_endorsement_thresholds"),Gender=="All" & At_least_items==5)
ts <- subset(read4("complete_score_summary"),Gender=="All")
tab3 <- subset(read4("all_endorsement_thresholds"),Level=="Overall" & Gender=="All")
write_out(tab3,"M4D/Table_03_thresholds.csv")
h <- subset(hi,Level=="Country")
h <- h[order(-h$People_pct,h$Country),]
h$Rank <- seq_len(nrow(h))
write_out(h[c(1:5,46:50),],"M4D/Table_04_high_and_low.csv")
reg <- subset(ts,Level!="Country")
stopifnot(all(reg$Minimum>=1),all(reg$Maximum<=4))
ix <- match(reg$Region,subset(hi,Level!="Country")$Region)
for(j in items) {
 p <- subset(a,Level!="Country" & Item==j)
 reg[[j]] <- p$Agree_pct[match(reg$Region,p$Region)]
}
reg$Mean_of_six_pct <- rowMeans(reg[items])
reg$At_least_5_n <- subset(hi,Level!="Country")$People_n[ix]
reg$At_least_5_pct <- 100*reg$At_least_5_n/reg$Complete_n
reg$Basis <- "Pooled unweighted respondents. Means use complete scores (1-4). Item percentages use valid ratings per item."
write_out(reg,"M4D/Table_04b_regional.csv")
file_refs <- file.path("input", c("AI_delegation_Fig2.csv","Gaming_Fig1.csv","Social_Fig2_private.csv"))
if(!all(file.exists(file_refs))) {
  message("Article files absent. The private project includes three reference CSVs in input/. Tables 3 through 4b are complete.")
} else {
  ref <- lapply(file_refs,csv_in)
  stopifnot(identical(as.integer(sapply(ref,ncol)),c(5L,10L,15L)),nrow(r)==50L)
  for(k in seq_along(ref)) {
    z <- ref[[k]]
    stopifnot(nrow(z)==35L,!anyDuplicated(z$Country),setequal(z$Country,ref[[1]]$Country),
               all(z$Country %in% r$Country),all(z[-1]>=0 & z[-1]<=100))
  }
  # Country order changes across studies. Join on verified country names only.
  joined <- r
  for(k in seq_along(ref)){
    z <- ref[[k]][match(r$Country,ref[[k]]$Country),-1,drop=FALSE]
    names(z) <- paste0(c("AI_","Gaming_","Social_")[k],names(z))
    joined <- cbind(joined,z)
  }
  joined$Reference_available <- r$Country %in% ref[[1]]$Country
  stopifnot(sum(joined$Reference_available)==35, !anyDuplicated(joined$Country),
    max(abs(rowMeans(r[paste0("Agree_pct_R",7:12)])-r$Mean_of_six_pct))<1e-8)
  write_out(joined,"M4D/Figures_AB_all_article_values.csv")
  refs <- c("Yankouskaya et al. 2026, AI & Society, Fig. 2, doi:10.1007/s00146-026-02858-5",
            "Yankouskaya et al. 2026, ECCE, Fig. 1, doi:10.1145/3822301.3822305",
            "Beyond a straight line, review manuscript, Fig. 2, left",
            "Beyond a straight line, review manuscript, Fig. 2, right")
  pooled <- read4("respondent_vs_country_mean")
  data_blocks <- list(setNames(r[paste0("Agree_pct_R",7:12)],items),ref[[1]][-1],ref[[2]][-1],
                      ref[[3]][2:10],ref[[3]][11:15])
  sources <- c("Ithra 2026, A and B","AI delegation","Gaming symptoms","Social media symptoms","Low social media wellbeing")
  text_values <- list(rep(NA_real_,6),c(60.6,49.8,45.3,75.7),
                      c(13.8,11.1,27.1,58.9,23.0,24.6,20.4,33.6,20.4),rep(NA_real_,9),rep(NA_real_,5))
  met <- do.call(rbind,lapply(1:5,function(i){
    z <- data_blocks[[i]]
    observed <- colMeans(z)
    avg35 <- if(i==1) colMeans(z[joined$Reference_available,]) else observed
    tolerance <- c(0,.55,.10,.10,.10)[i]
    body <- text_values[[i]]
    data.frame(Outcome=sources[i],Item=names(z),Countries=nrow(z),Country_mean_pct=observed,
      Shared_35_mean_pct=avg35,Min_pct=sapply(z,min),Max_pct=sapply(z,max),
      Paper_text_pct=body,Review_difference=ifelse(is.na(body),NA,abs(observed-body)>tolerance+1e-8),
      Pooled_agreement_pct=if(i==1) pooled$Agree_pct else NA,
      Source=c("Current survey, valid responses per item",refs)[i],row.names=NULL)
  }))
  write_out(met,"M4D/Article_item_means.csv")
  overview <- data.frame(Panel=c("Ithra A","Ithra B","AI delegation","Gaming","Social media","Low wellbeing"),
    Survey=c(2026,2026,rep(2023,4)),Countries=c(50,50,rep(35,4)),
    Sample_n=c(32787,32787,30994,24733,30994,30994),
    Population=c(rep("AI users aged 18 to 84 with 4-6 valid ratings",2),"Adults online","Past-year gamers",rep("Adults with symptom data",2)),
    Event=c(rep("Strongly or somewhat agree",2),"Would delegate a role","Symptom present","Item >= 4 of 5","Item <= 2 of 5"),
    Items=c(6,6,4,9,9,5),Basis=c(rep("Unweighted, valid per item",2),rep("Weighted within country",4)),
    Order=c("Global, mean of six","Regional, mean of six","Source figure order","Source figure order","Five region groups","Five region groups"),
    Source=c("Current 2026, Figure A","Current 2026, Figure B",refs))
  write_out(overview,"M4D/Article_comparison.csv")
  # Render an editable CSV companion and vector tables. Do not treat measures as interchangeable.
  pdf(outpath("M4D/Prevalence_comparison.pdf"),width=13.5,height=10.8,pointsize=11,useDingbats=FALSE)
  ink <- "#15334B";mut <- "#415C6D";blue <- "#126661"
  panel <- function(title,description,headers,dat,widths,breaks,foot,align=integer(),marks=integer()){
    n <- nrow(dat); stopifnot(ncol(dat)==length(widths))
    par(mar=c(0,0,0,0),family="Helvetica",xaxs="i",yaxs="i")
    plot.new();plot.window(c(0,100),c(0,100))
    text(4,96.8,"ITHRA    /    RELATIONAL DEPENDENCY                                         STUDY COMPARISON",pos=4,offset=0,col=blue,cex=.9,font=2)
    text(4,92.6,title,pos=4,offset=0,col=ink,cex=1.85,font=2)
    text(4,88.8,description,pos=4,offset=0,col=mut,cex=1.02)
    x <- 4+c(0,cumsum(widths))*92/sum(widths)
    ht <- min(5.8,73/n); y <- 82.5-(seq_len(n)-.5)*ht
    rect(4,82.5,96,86.2,col=ink,border=NA)
    for(i in seq_len(n))rect(4,y[i]-ht/2,96,y[i]+ht/2,col=if(i%%2)"#F0F5F7" else "#FFFFFF",border=NA)
    for(i in marks) rect(x[i],82.5-n*ht,x[i+1],82.5,col="#DAEFE9",border=NA)
    for(j in seq_along(widths)){
      at <- if(j %in% align) x[j]+.45 else (x[j]+x[j+1])/2
      a <- if(j %in% align) 0 else .5
      text(at,84.35,headers[j],adj=c(a,.5),font=2,cex=.91,col="white")
      text(at,y,as.character(dat[[j]]),adj=c(a,.5),font=if(j==1 || j%in%marks)2 else 1,
           cex=if(n>40).76 else if(n>22).91 else .95,col=if(j%in%marks)blue else ink)
    }
    for(i in breaks) segments(4,82.5-ht*i,96,82.5-ht*i,col="#80A8AC",lwd=1.1)
    for(i in seq_along(foot))text(4,7.1-1.9*(i-1),foot[i],adj=c(0,.5),col=mut,cex=.84)
  }
  fmt <- function(x,digits=1)ifelse(is.na(x),"-",formatC(x,format="f",digits=digits))
  z <- overview
  panel("What each percentage measures","Figures A and B use the same item estimates. Regional rows in Figure B pool valid responses.",
    c("Panel","Year","Countries","Study n","Items","Event","Basis","Display"),
    z[c(1:4,7,6,8,9)],c(15,6,8,7,5,24,22,19),c(2,3,4),c(
    "1   AI delegation. Yankouskaya et al. (2026), AI & Society, Fig. 2. DOI 10.1007/s00146-026-02858-5.",
    "2   Gaming. Yankouskaya et al. (2026), ECCE, Fig. 1. DOI 10.1145/3822301.3822305.",
    "3   Social media and low wellbeing. Beyond a straight line, review manuscript, Fig. 2. For internal use only."),c(1,6,7,8))
  text(4,41,"How to read the comparison",adj=0,cex=1.45,font=2,col=ink)
  explain <- c("The 2026 study includes 32,787 AI users aged 18-84 with four or more valid ratings. Item denominators exclude DK.",
   "Article 1 covers adults online, Article 2 covers past-year gamers and Article 3 requires symptom data. All three use the 2023 survey.",
   "The next page shows all 50 countries. A dash identifies one of the 15 countries missing from the earlier figures.",
   "The third page gives each country equal influence. The shared-country column uses the same 35 countries for every item.",
   "Earlier values were transcribed at the precision printed in the figures. A few means differ from the accompanying article text.",
   "The measures differ in wording, thresholds and target samples. Their percentages cannot establish a change over time.")
  text(4,36-4.3*(0:5),explain,adj=0,col=mut,cex=1.03)
  J <- joined
  map <- data.frame(Country=J$Country,Global=J$Rank_global,Region=J$Rank_region,
      lapply(J[paste0("Agree_pct_R",7:12)],fmt),Mean=fmt(J$Mean_of_six_pct),
      Companion=fmt(J$AI_Companion,0),Gaming=fmt(J$Gaming_Escape),Social=fmt(J$Social_Escape),Low=fmt(J$Social_Relationships))
  panel("Country estimates from Figures A and B alongside the three studies",
    "Values are percentages. A is the global rank. B is the rank within the country's 2026 study region.",
    c("Country","A","B",items,"Mean","Companion","Game","Social","Low rel."),map,
    c(16,3,3,rep(5.2,6),6,9,6,6,7),integer(),c(
      "Mean is the arithmetic mean of the six item percentages. Each item has its own denominator. The two rankings use the same six estimates.",
      "Companion = willingness to delegate companionship. Game and Social = escape symptoms in gaming and social media. Low rel. = low relationship wellbeing.",
      "These four illustrative outcomes show how the reference figures differ. Figures_AB_all_article_values.csv includes every outcome and the region names."),1,10)
  cv <- data.frame(study=met$Outcome,item=gsub("_"," ",met$Item),countries=met$Countries,
         mean=fmt(met$Country_mean_pct,2),shared=fmt(met$Shared_35_mean_pct,2),min=fmt(met$Min_pct),
         max=fmt(met$Max_pct),body=fmt(met$Paper_text_pct),flag=ifelse(met$Review_difference %in% TRUE,"Check",""))
  panel("Item percentages across countries","All-country and shared-country means use equal country contributions. The article text is shown separately.",
     c("Outcome","Item","Countries","All (%)","Shared 35","Minimum","Maximum","Text (%)","Review"),
     cv,c(23,16,9,9,10,9,9,8,7),c(6,10,19,28),
     c("A dash means no separate article-text value was used. Previous studies use the rounded percentages printed in their figures.",
     "Check flags differences above 0.10 percentage points for the gaming figure or 0.55 for AI delegation, allowing for rounding in both sources.",
     "Ranges refer to all countries in each figure. The social media manuscript is a review copy. Its results should remain private."),c(1,2),5)
  dev.off()
}
