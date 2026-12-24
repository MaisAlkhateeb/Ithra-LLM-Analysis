# Immediate observed benchmarks and logical bounds. Re-run after each M4C
# imputation to compare available estimates and their changes side by side.
source("R/common.R")
source("R/03b_core.R")
d <- study()
x <- as.matrix(mi_get(d)[mi_items])
obs <- mi_estimates(x, d$Country)
filled <- function(value) {
  m <- x
  m[is.na(m)] <- value
  mi_estimates(m, d$Country)$estimate
}
comp <- obs[c("measure","unit","n","estimate")]
names(comp)[3:4] <- c("observed_n", "observed")
comp$eligible_n <- nrow(x)
comp$lowest_possible <- filled(1L)
comp$highest_possible <- filled(4L)
comp$complete_only <- mi_estimates(x[complete.cases(x),], d$Country[complete.cases(x)])$estimate
comp$complete_n <- sum(complete.cases(x))
write_out(comp, "M4H/observed_bounds.csv")
# Explicitly report absent models. Never substitute a single deterministic completion.
for (method in c("polr","pmm")) {
  var <- if (method=="polr") "ITHRA_MI_ITER_POLR" else "ITHRA_MI_ITER_PMM"
  iters <- as.integer(Sys.getenv(var, Sys.getenv("ITHRA_MI_ITER","20")))
  src <- outpath(sprintf("M4C/fy27/%s_m20_iter%d/pooled.csv", method, iters))
  vals <- se <- diff <- rep(NA_real_, nrow(comp))
  status <- "Not run or pooling unavailable"
  if (file.exists(src)) {
    a <- read.csv(src, check.names=FALSE)
    stopifnot(identical(a$measure, obs$measure), all(a$method==method),
              max(abs(a$observed-obs$estimate)) < 1e-7, all(a$m == 20L),
              all(a$completed_n==32787L), all(a$iterations==iters))
    vals <- a$pooled
    se <- a$se
    diff <- vals - comp$observed
    status <- "Available. Inspect method-specific logs and traces."
  }
  comp[[paste0(method, "_status")]] <- status
  comp[[paste0(method, "_iterations")]] <- iters
  comp[[paste0(method, "_pooled")]] <- vals
  comp[[paste0(method, "_se")]] <- se
  comp[[paste0(method, "_change")]] <- diff
}
write_out(comp, "M4H/sensitivity.csv")
limits <- data.frame(
  topic=c("Eligibility", "Don’t know", "Bounds", "Change", "Country comparisons",
          "Gender", "Bayesian item model", "Interpretation"),
  limitation=c(
    "Only prior users aged 18 to 84 with at least four substantive ratings are represented.",
    "Imputations assume missing at random given predictors. Genuine uncertainty may violate this assumption.",
    "Assigning all DK ratings the minimum or maximum gives limits on completed means, not fitted results.",
    "Item changes are percentage points. Score changes use the observed participant mean on a 1 to 4 scale.",
    "Both prevalence estimates use the same cohort. Translation equivalence and invariance require separate evidence.",
    "Country adjustment and age curves address observed composition only. Estimates are associations.",
    "The primary model assumes conditional independence. Residual within-person dependence could narrow intervals.",
    "Agreement and high endorsement do not establish a clinical diagnosis or causal effect."
  ))
write_out(limits, "M4H/limitations.csv")

# Model 2. Keep observed eligibility fixed when varying the treatment of DK.
# The complete-only restriction changes the denominator and is labelled separately.
weighted <- study(weights=TRUE)
stopifnot(identical(weighted$ID,d$ID))
cases <- function(data,mat,tag) data.frame(Scenario=tag,paired_levels(paired_country(data,mat)))
high <- x
high[is.na(high)] <- 4
cc <- complete.cases(x)
scenario <- list(cases(weighted,x,"Observed / DK supplies no endorsement"),
                 cases(weighted,high,"Upper bound / DK strongly agrees"),
                 cases(weighted[cc,],x[cc,],"Six substantive answers only"))
item_scenarios <- list(data.frame(Scenario="Observed",item_pairs(weighted,strata=FALSE)))
score_scenarios <- list(data.frame(Scenario="Observed",mean_scores(weighted)))
for(method in c("polr","pmm")) {
  iter <- comp[[paste0(method,"_iterations")]][1]
  path <- outpath(sprintf("M4C/fy27/%s_m20_iter%d/paired_pooled.csv",method,iter))
  if (file.exists(path) && comp[[paste0(method,"_status")]][1]!="Not run or pooling unavailable") {
    pooled <- csv_in(path)
    ref <- paired_country(weighted)
    stopifnot(identical(pooled$Country,ref$Country),all(pooled$N==ref$N),
              identical(pooled$Region,ref$Region))
    for (stem in c("scores","items")) {
      csv <- file.path(dirname(path),paste0(stem,"_pooled.csv"))
      if (!file.exists(csv)) next
      value <- data.frame(Scenario=paste("Mean across imputations",method),csv_in(csv))
      stopifnot(sum(value$N[value$Level=="Overall"])==32787L*if(stem=="items") 6L else 1L)
      if (stem=="scores") score_scenarios[[method]] <- value else item_scenarios[[method]] <- value
    }
    scenario[[method]] <- data.frame(Scenario=paste("Mean across imputations",method),paired_levels(pooled))
  }
}
write_out(do.call(rbind,scenario),"M4H/threshold_sensitivity.csv")
write_out(do.call(rbind,item_scenarios),"M4H/item_sensitivity.csv")
write_out(do.call(rbind,score_scenarios),"M4H/score_sensitivity.csv")
