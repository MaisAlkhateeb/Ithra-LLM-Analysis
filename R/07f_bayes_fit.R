# Fit independently of the country-only baseline and imputation stages.
source("R/07e_hierarchical.R")
local({
  need(c("Rcpp","posterior"))
  jobs <- hh_workers()
  d <- hh_study()
  dat <- hh_data(d)
  message(nrow(d)," participants, ",sum(dat$N)," valid responses across ",nrow(dat$N)," countries")
  invisible(hh_fit(dat,hh_folder(),jobs))
})
