# Fit independently of the country-only baseline and imputation stages.
source("R/07e_hierarchical.R")
local({
  need(c("Rcpp","posterior"))
  jobs <- as.integer(Sys.getenv("ITHRA_CHAINS","1"))
  cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",if(nzchar(Sys.getenv("SLURM_JOB_ID"))) "1" else "4"))
  if (!jobs %in% 1:4 || !is.finite(cores) || jobs>cores || (.Platform$OS.type=="windows" && jobs>1L))
    stop("Choose ITHRA_CHAINS between 1 and 4 within your CPU allocation. Use 1 on Windows.")
  d <- hh_study()
  dat <- hh_data(d)
  message(nrow(d)," participants, ",sum(dat$N)," valid responses across ",nrow(dat$N)," countries")
  invisible(hh_fit(dat,hh_folder(),jobs))
})
