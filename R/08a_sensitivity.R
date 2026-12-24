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
  src <- outpath(sprintf("M4C/%s_m20_iter%d/pooled.csv", method, iters))
  vals <- se <- diff <- rep(NA_real_, nrow(comp))
  status <- "Not run or pooling unavailable"
  if (file.exists(src)) {
    a <- read.csv(src, check.names=FALSE)
    stopifnot(identical(a$measure, obs$measure), all(a$method==method),
              max(abs(a$observed-obs$estimate)) < 1e-7, all(a$m == 20L),
              all(a$completed_n==33102L), all(a$iterations==iters))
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
    "Only prior users aged 18 to 85 with one or more substantive ratings are represented.",
    "Imputations assume missing at random given predictors. Genuine uncertainty may violate this assumption.",
    "Assigning all DK ratings the minimum or maximum gives limits on completed means, not fitted results.",
    "Item changes are percentage points. Total changes are score points against the complete-case mean.",
    "Sample estimates are unweighted. Translation equivalence and invariance require separate evidence.",
    "Country adjustment and age curves address observed composition only. Estimates are associations.",
    "The primary model assumes conditional independence. Residual within-person dependence could narrow intervals.",
    "Agreement and high endorsement do not establish a clinical diagnosis or causal effect."
  ))
write_out(limits, "M4H/limitations.csv")
