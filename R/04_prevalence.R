# M4D | Observed, unweighted estimates. Run from the project root after M4B.
# Uses base R. No imputation or survey weighting is invoked here.
source("R/common.R")
source("R/04_helpers.R")
d <- m4d_setup(study())
groups <- m4d_groups(d)
put4 <- function(x,name) write_out(x,paste0("M4D/",name,".csv"))

# Demographics. Match the manuscript's population SD of age, including the age-85 group.
e <- tolower(trimws(as.character(d$Education)))
edu <- ifelse(grepl("^(1$|primary|lower)",e),1L,
       ifelse(grepl("^(2$|secondary)",e),2L,
       ifelse(grepl("^(3$|tertiary|bachelor)",e),3L,
       ifelse(grepl("^(4$|advanced|postgrad|master)",e),4L,
       ifelse(grepl("^(5$|prefer|refus)",e),5L,NA_integer_)))))
if (anyNA(edu)) stop("Check the education labels before producing Table 1.")
dem <- do.call(rbind,lapply(groups,function(g) {
  ix <- g$ix
  a <- d$Age[ix]
  counts <- c(table(factor(d$Gender[ix],levels=m4d_genders)),
              table(factor(d$AgeGroup[ix],levels=m4d_bands)),
              table(factor(edu[ix],levels=1:5)))
  stopifnot(sum(counts[1:2])==length(ix),sum(counts[3:7])==length(ix),
            sum(counts[8:12])==length(ix))
  names(counts) <- c(m4d_genders,"Age18_24","Age25_54","Age55_64","Age65_84","Age85",
                     "Primary_lower","Secondary","Tertiary","Advanced_tertiary","Prefer_not_to_say")
  p <- 100*counts/length(ix)
  names(p) <- paste0(names(p),"_pct")
  names(counts) <- paste0(names(counts),"_n")
  data.frame(Level=g$Level,Region=g$Region,Country=g$Country,Total_N=length(ix),
             Valid_LLM_N=length(ix),Male_pct=p[1],Female_pct=p[2],Age_mean=mean(a),
             Age_SD_population=sqrt(mean((a-mean(a))^2)),as.list(p[-(1:2)]),as.list(counts),
             row.names=NULL)
}))
stopifnot(dem$Male_n[1]==16972L,dem$Female_n[1]==16130L,dem$Age85_n[1]==1L,
          dem$Secondary_n[1]==17602L,round(dem$Age_mean[1],2)==37.49)
put4(dem,"Table1_by_region_country")

# Observed item agreement, separate four-option counts, age x gender breakdown.
a4 <- m4d_agreement(d,groups)
base4 <- a4[a4$Gender=="All" & a4$AgeGroup=="All",]
put4(base4,"agreement")
put4(a4[a4$Gender!="All" | a4$AgeGroup!="All",],"agreement_by_age_gender")
overall4 <- base4[base4$Level=="Overall",]
countries4 <- base4[base4$Level=="Country",]

# The ranking is the arithmetic mean of six item percentages, never a pooled score.
r4 <- reshape(countries4[c("Region","Country","Eligible_n","Item","Agree_pct")],
              idvar=c("Region","Country","Eligible_n"), timevar="Item",direction="wide",sep="_")
pcols4 <- paste0("Agree_pct_",m4d_items)
stopifnot(all(is.finite(as.matrix(r4[pcols4]))))
r4$Mean_of_six_pct <- rowMeans(r4[pcols4])
r4$Rank_global <- rank(-r4$Mean_of_six_pct,ties.method="min")
r4$Rank_region <- ave(-r4$Mean_of_six_pct,r4$Region,FUN=function(v) rank(v,ties.method="min"))
r4 <- r4[order(r4$Rank_global,r4$Country),]
put4(r4,"country_ranks")
pooled <- overall4[c("Item","Valid_n","Agree_n","Agree_pct")]
pooled$Equal_country_mean_pct <- colMeans(r4[pcols4])
pooled$Equal_minus_pooled_pp <- pooled$Equal_country_mean_pct-pooled$Agree_pct
put4(pooled,"respondent_vs_country_mean")
# Check each highlighted country's eligible and complete-case percentages independently.
focus <- countries4[countries4$Country %in% m4d_focus,]
focus$Rank_item <- ave(-countries4$Agree_pct,countries4$Item,
                       FUN=function(x) rank(x,ties.method="min"))[countries4$Country %in% m4d_focus]
focus$Rank_six <- r4$Rank_global[match(focus$Country,r4$Country)]
focus$Mean_of_six_pct <- r4$Mean_of_six_pct[match(focus$Country,r4$Country)]
focus$Above_pooled_pp <- focus$Agree_pct-overall4$Agree_pct[match(focus$Item,overall4$Item)]
focus$Complete_n <- focus$Complete_agree_n <- 0L
for (k in seq_len(nrow(focus))) {
  ix <- d$Country==focus$Country[k]
  ratings <- d[[focus$Item[k]]]
  cc <- ix & !is.na(d$Total)
  focus$Complete_n[k] <- sum(cc)
  focus$Complete_agree_n[k] <- sum(ratings[cc] %in% 3:4)
  stopifnot(focus$Valid_n[k]==sum(ix & ratings %in% 1:4),
            focus$Agree_n[k]==sum(ix & ratings %in% 3:4))
}
focus$Complete_pct <- m4d_pct(focus$Complete_agree_n,focus$Complete_n)
focus$Complete_minus_available_pp <- focus$Complete_pct-focus$Agree_pct
put4(focus,"Egypt_India_Nigeria_check")
# Ecological association across 50 countries, distinct from participant-level estimates.
cm <- cor(r4[pcols4],method="pearson")
dimnames(cm) <- list(m4d_items,m4d_items)
put4(data.frame(Item=m4d_items,cm,row.names=NULL),"country_level_Pearson")

# Unadjusted gender contrasts use valid item denominators and six observed ratings for the total.
sex <- a4[a4$Level=="Overall" & a4$Gender!="All" & a4$AgeGroup=="All",]
gs <- function(gender) {
  v <- sex[sex$Gender==gender,]
  score <- d$Total[d$Gender==gender & !is.na(d$Total)]
  data.frame(Outcome=c(m4d_items,"Total"),Units=c(rep("Agreement percentage",6),"Score points"),
             Valid_n=c(v$Valid_n,length(score)),Agree_n=c(v$Agree_n,NA_integer_),
             Estimate=c(v$Agree_pct,mean(score)),SD_score=c(rep(NA_real_,6),sd(score)))
}
sc <- merge(gs("Male"),gs("Female"),by=c("Outcome","Units"),suffixes=c("_male","_female"))
sc$Female_minus_male <- sc$Estimate_female-sc$Estimate_male
sc$Difference_units <- ifelse(sc$Outcome=="Total","Score points","Percentage points")
put4(sc[match(c(m4d_items,"Total"),sc$Outcome),],"gender_contrasts")

# Observed score and all six exploratory endorsement thresholds.
stopifnot(sum(!is.na(d$Total))==30075L,
          isTRUE(all.equal(as.numeric(d$Total),as.numeric(rowSums(d[m4d_items])))))
sum4 <- list()
thr4 <- list()
k <- 0L
for (g in groups) for (sx in c("All",m4d_genders)) {
  ix <- g$ix
  if (sx!="All") ix <- ix[d$Gender[ix]==sx]
  ok <- ix[!is.na(d$Total[ix])]
  y <- d$Total[ok]
  endorse <- rowSums(d[ok,m4d_items,drop=FALSE]>=3)
  k <- k+1L
  sum4[[k]] <- data.frame(Level=g$Level,Region=g$Region,Country=g$Country,Gender=sx,
                          Eligible_n=length(ix),Complete_n=length(y),Mean=mean(y),
                          SD_sample=sd(y),Median=median(y),Minimum=min(y),Maximum=max(y))
  n_agree <- vapply(1:6,function(t) sum(endorse>=t),numeric(1))
  thr4[[k]] <- data.frame(Level=g$Level,Region=g$Region,Country=g$Country,Gender=sx,
                          Complete_n=length(y),At_least_items=1:6,People_n=n_agree,
                          People_pct=m4d_pct(n_agree,rep(length(y),6)))
}
put4(do.call(rbind,sum4),"complete_score_summary")
put4(do.call(rbind,thr4),"all_endorsement_thresholds")
source("R/04_heatmaps.R")
m4d_heatmaps(a4,r4,outpath("M4D/Agreement_heatmaps.pdf"))
message("M4D complete. Primary percentages use observed valid answers only.")
