# M4G-1B uses the original binary item model with a strict event definition.
source("R/07g_validation.R")
strong_items <- function(d) {
  # Preserve the observed mask. The standard binary likelihood counts ratings
  # >= 3 as positive. Collapse the two middle ratings to non-endorsement here.
  for (j in paste0("R",7:12)) {
    x <- d[[j]]
    stopifnot(all(is.na(x) | x %in% 1:4))
    d[[j]][which(x == 3)] <- 2L
    stopifnot(identical(d[[j]] >= 3, x == 4))
  }
  d
}
strong_fit <- function(holdout=FALSE) {
  need(c("posterior","Rcpp"))
  d <- strong_items(hh_study())
  folder <- dirname(outpath("M4G/1B/chain_1.rds"))
  jobs <- hh_workers()
  if (holdout) {
    hh_holdout(d, file.path(folder,"holdout"),strong=TRUE)
  } else {
    chains <- hh_fit(hh_data(d),folder,jobs,strong=TRUE)
    hh_report(d,chains,folder)
  }
}
