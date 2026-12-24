# OPTIONAL M4D sensitivity. This script reads the original survey weights.
# It leaves the unweighted results and the analysis population unchanged.
source("R/common.R")
source("R/04_helpers.R")
full4 <- study(weights=TRUE,full=TRUE)
eligible4 <- m4d_setup(study(weights=TRUE))
wi4 <- match(eligible4$ID,full4$ID)
stopifnot(nrow(full4)==40002L,!anyDuplicated(full4$ID),!anyNA(wi4),
          all(is.finite(full4$Weight)),all(full4$Weight>0),
          all(full4$Weight[wi4]==eligible4$Weight))
put_w <- function(x,name) write_out(x,paste0("optional_weights/",name,".csv"))

# Observe the exact distribution within each country before eligibility exclusions.
# Which grouping reproduces the distinct weights? These are empirical matches.
# No target proportions or provider calibration method can be inferred uniquely.
target <- nrow(full4)/length(unique(full4$Country))
strata4 <- function(g) {
  country <- as.character(g$Country[1])
  w <- g$Weight
  if (diff(range(w))<1e-8) return(list(name="Country only",id=rep("Whole country",nrow(g))))
  constant <- function(k) all(vapply(split(w,k),function(x) diff(range(x))<1e-8,logical(1)))
  sex <- as.character(g$Gender)
  if (constant(sex)) return(list(name="Gender",id=sex))
  # Audit the original provider bands in all 40,002 cases. Analysis tables use the six study age groups.
  band <- cut(g$Age,c(17,24,54,64,Inf),labels=c("18-24","25-54","55-64","65+"))
  if (constant(paste(sex,band))) return(list(name="Gender and age band",id=paste(sex,band)))
  field <- switch(country,"Kuwait"="QNATIONALITYCODE_KU",
                  "Saudi Arabia"="QNATIONALITYCODE_SA","UAE"="QNATIONALITYCODE_UAE",
                  "United States"="QREGION_US_CODE","Canada"="QREGION_CA",NULL)
  if (!is.null(field) && field %in% names(g) && !anyNA(g[[field]])) {
    a <- g[[field]]
    if (country=="Canada") {
      category <- ifelse(a==2,"British Columbia",ifelse(a==9,"Quebec","Other provinces and territories"))
      rule <- "Gender and grouped residence"
    } else if (country=="United States") {
      category <- c("Northeast","Midwest","South","West")[as.integer(a)]
      rule <- "Gender and US region"
    } else {
      category <- ifelse(a==1,"national","all other nationality codes")
      rule <- "Gender and national status"
    }
    if (!anyNA(category) && constant(paste(sex,category)))
      return(list(name=rule,id=paste(sex,category)))
  }
  list(name="Residual variation within tested groups",id=paste(sex,band))
}
checks4 <- list()
cells4 <- list()
for (country in sort(unique(full4$Country))) {
  g <- full4[full4$Country==country,,drop=FALSE]
  w <- g$Weight
  group <- strata4(g)
  baseline <- target/nrow(g)
  predicted <- ave(w,group$id,FUN=mean)
  checks4[[country]] <- data.frame(Country=country,Full_n=nrow(g),
    Eligible_n=sum(eligible4$Country==country),Full_weight_sum=sum(w),
    Equal_country_target=target,Residual_from_target=sum(w)-target,
    Country_factor=baseline,Minimum=min(w),Median=median(w),Maximum=max(w),
    Max_within_country_multiplier=max(w)/baseline,
    Distinct_weights=length(unique(round(w,8))),Observed_pattern=group$name,
    Max_deviation_from_cell_mean=max(abs(predicted-w)),
    Full_Kish_effective_n=sum(w)^2/sum(w^2),Eligible_weight_sum=sum(w[g$ID %in% eligible4$ID]))
  cells4[[country]] <- do.call(rbind,lapply(split(w,group$id),function(v)
    data.frame(Full_n=length(v),Sample_share_pct=100*length(v)/nrow(g),
               Weighted_share_pct=100*sum(v)/sum(w),Weight_sum=sum(v),
               Country_factor=baseline,Within_country_multiplier=mean(v)/baseline,
               Mean_weight=mean(v),Minimum=min(v),Maximum=max(v))))
  cells4[[country]] <- data.frame(Country=country,Observed_pattern=group$name,
                                 Cell=rownames(cells4[[country]]),cells4[[country]],row.names=NULL)
}
checks4 <- do.call(rbind,checks4)
cells4 <- do.call(rbind,cells4)
stopifnot(sum(cells4$Full_n)==40002L,sum(checks4$Eligible_n)==32787L,
          max(abs(checks4$Residual_from_target))<1e-5)
put_w(checks4,"country_weight_audit")
put_w(cells4[order(-cells4$Maximum),],"weight_cells")

# Compare the same respondents and valid ratings under both estimators.
r4w <- m4d_agreement(eligible4,m4d_groups(eligible4),eligible4$Weight)
r4w$Basis <- ifelse(r4w$Level=="Country","Within country","Pooled valid responses")
main4w <- r4w[r4w$AgeGroup=="All" & r4w$Gender=="All",]
if (file.exists(file.path("output","M4D","agreement.csv"))) {
  previous4 <- read.csv(file.path("output","M4D","agreement.csv"),fileEncoding="UTF-8")
  ids <- function(z) with(z,paste(Level,Region,Country,Item,sep="|"))
  jj <- match(ids(main4w),ids(previous4))
  stopifnot(!anyNA(jj),all(main4w$Agree_n==previous4$Agree_n[jj]),
            all(main4w$Valid_n==previous4$Valid_n[jj]))
}
put_w(main4w,"item_comparison")
put_w(r4w[r4w$AgeGroup!="All" | r4w$Gender!="All",],"item_comparison_by_age_gender")

# Split the overall change into that from the country factor alone, then the residual.
# Use the original sample to obtain the country factors. No recalibration after filtering.
cw <- checks4$Country_factor[match(eligible4$Country,checks4$Country)]
og <- main4w[main4w$Level=="Overall",]
og$Country_factor_only_pct <- vapply(og$Item,function(item) {
    r <- eligible4[[item]]
    100*sum(cw[r %in% 3:4])/sum(cw[!is.na(r)])
  },numeric(1))
og$Country_component_pp <- og$Country_factor_only_pct-og$Agree_pct
og$Within_component_pp <- og$Weighted_pct-og$Country_factor_only_pct
stopifnot(max(abs(og$Difference_pp-og$Country_component_pp-og$Within_component_pp))<1e-8)
put_w(og,"overall_change_components")

# The wide range in original weights can reflect both country and within-country adjustment.
v <- cells4[which.max(cells4$Maximum),]
notes <- data.frame(Topic=c("Scope","Estimator","Country balance","Within-country pattern",
                            "Largest observed cell weight","Interpretation","Effective n","Open question"),
  Explanation=c(
    "Item-level comparison of 32,787 AI users aged 18 to 84. Overall and regional rates pool valid responses.",
    "Difference in percentage points equals weighted minus unweighted agreement. The same valid answers enter both.",
    sprintf("All full country weights sum to %.2f each. Divide this by the full country n for the country factor.",target),
    "The within-country multiplier divides the mean cell weight by the country factor. Patterns describe the observed file.",
    sprintf("%s, %s. The %d respondents in this group have a country factor of %.5f and an average multiplier of %.5f. Their product is %.6f.",
            v$Country,v$Cell,v$Full_n,v$Country_factor,v$Within_country_multiplier,v$Mean_weight),
    "A small cell with a higher weighted than sample share has a multiplier above one. The weighted shares do not independently establish population targets.",
    "Kish effective n is the squared sum of weights divided by their sum of squares. It describes weight dispersion only.",
    "Ask Sync to confirm country targets, demographic cells, calibration algorithm and trimming rules. The codebook labels allwt without specifying a formula."
  ))
put_w(notes,"interpretation")
message("Optional weight comparison complete. See output/optional_weights/.")
