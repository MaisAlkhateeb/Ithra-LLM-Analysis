# Two estimands, each run with and without the original country weights.
# Execute with Rscript run.R models after M4A and M4B. Base R only.
source("R/common.R")
source("R/04p_paired.R")

source("R/04p_items.R")

compare_models <- function() {
  full <- study(weights=TRUE,full=TRUE)
  users <- full[full$AgeOK & full$Yes,]
  d <- users[users$Eligible,]
  stopifnot(nrow(users)==33193L,nrow(d)==32787L,all(d$Valid>=4),all(users$Blank==0),
            all(d$Score>=1 & d$Score<=4),!anyDuplicated(d$ID))
  m1 <- item_pairs(d)
  overall <- m1[m1$AgeGroup=="All" & m1$Gender=="All",]
  write_out(overall,"M4D/paired_items.csv")
  write_out(m1,"M4D/paired_items_by_age_gender.csv")
  # Removing even the minimum-answer requirement is a separate analysis.
  # An all-DK respondent supplies zero substantive ratings to Model 1.
  loose <- item_pairs(users,strata=FALSE)
  write_out(loose,"M4D/paired_items_all_users.csv")
  means <- mean_scores(d)
  write_out(means,"M4D/paired_scores.csv")
  m2 <- paired_levels(run_paired())
  stopifnot(sum(overall$N[overall$Level=="Overall"])==193488,
            all(overall$N<=overall$Cohort_n), all(loose$N>=overall$N),
            all(m2$N==means$N[match(paste(m2$Region,m2$Country),paste(means$Region,means$Country))]))
  # Display the two response definitions together. A difference within a row
  # isolates weighting. Differences between rows represent different outcomes.
  tmp <- overall[overall$Level=="Overall",]
  a <- tmp[names(m2)]
  a$Model <- "1 - Individual items"
  a$Outcome <- tmp$Item
  b <- m2[m2$Level=="Overall",]
  b$Model <- "2 - Four of six"
  b$Outcome <- "At least 4"
  comp <- rbind(a,b)
  comp <- comp[c("Model","Outcome",setdiff(names(m2),c("Country","Level","Region")))]
  write_out(comp,"M4D/paired_models.csv")
  source("R/04m_summary.R",local=TRUE)
  model_figure(comp,means[means$Level=="Overall",],outpath("M4D/paired_models.pdf"))
  print(comp,row.names=FALSE)
}
compare_models()
