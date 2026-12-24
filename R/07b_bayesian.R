# Slow, opt-in analysis of observed responses, independent of imputation.
source("R/common.R")
source("R/07b_hmc_functions.R")
dat <- hmc_cells(study())
stopifnot(sum(dat$n)==193488L, nrow(dat$n)==50L)
write_out(data.frame(country=rep(rownames(dat$n),6),
                     item=rep(colnames(dat$n),each=nrow(dat$n)),
                     agree_n=c(dat$y), valid_n=c(dat$n)), "M4G/hmc_cells.csv")
pilot <- hmc_init(dat)
write_out(data.frame(max_gradient_discrepancy=pilot$error, chains=4L,
                     warmup=2000L, kept_per_chain=2000L, steps_min=8L,
                     steps_max=20L, target_acceptance=.8), "M4G/hmc_settings.csv")
# Chain files allow diagnostics to be repeated without re-running the sampler.
for (k in 1:4) {
  message("HMC chain ",k," of 4")
  chain <- hmc_chain(pilot, seed=20261300L+k, warmup=2000L, retained=2000L)
  colnames(chain$draws) <- c("intercept", paste0("beta_R",8:12),
                             paste0("country_",rownames(dat$n)), "log_sigma")
  saveRDS(list(dat=dat, chain=chain),
          outpath(sprintf("M4G/hmc_chain_%d.rds",k)))
  write_out(data.frame(iteration=seq_len(nrow(chain$diagnostics)),
                       stage=rep(c("warmup","retained"),each=2000L),
                       chain$diagnostics),sprintf("M4G/hmc_chain_%d_steps.csv",k))
}
message("Run R/08b_posterior.R to inspect diagnostics, estimates and posterior predictive checks.")
