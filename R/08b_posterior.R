# Post-processing only. This file never starts the HMC sampler.
source("R/common.R")
source("R/07b_hmc_functions.R")
dat <- hmc_cells(study())
files <- vapply(1:4, function(k) outpath(sprintf("M4G/hmc_chain_%d.rds",k)), character(1))
if (!all(file.exists(files))) stop("First run R/07b_bayesian.R.")
runs <- lapply(files, readRDS)
stopifnot(all(vapply(runs, function(r) identical(dat, r$dat), logical(1))))
chains <- lapply(runs, function(r) r$chain)
stopifnot(length(unique(vapply(chains,function(a) a$seed, numeric(1))))==4,
          all(vapply(chains, function(a) nrow(a$draws)==2000L && a$warmup==2000L, logical(1))))
draws <- do.call(rbind,lapply(chains,function(a) a$draws))
stopifnot(all(is.finite(draws)))
chain_diag <- do.call(rbind, lapply(seq_along(chains), function(k) {
  a <- chains[[k]]
  s <- a$diagnostics[-seq_len(a$warmup),,drop=FALSE]
  data.frame(chain=k, seed=a$seed, warmup=a$warmup, kept=nrow(s),
             final_step=tail(s[,"step_size"],1), acceptance=mean(s[,"accepted"]),
             mean_accept_prob=mean(s[,"accept_prob"]), max_abs_energy_error=max(abs(s[,"delta_H"])),
             n_nonfinite=sum(!is.finite(s[,"delta_H"])), n_abs_energy_over_100=sum(abs(s[,"delta_H"]) > 100))
}))
write_out(chain_diag,"M4H/chain_diagnostics.csv")
# Classical split R-hat and estimated ESS from a monotone positive sequence of
# paired autocorrelations. Cap ESS at the draw count for conservative reporting.
describe_chain <- function(x) {
  halves <- matrix(x,ncol=8L)
  n <- nrow(halves)
  w <- mean(apply(halves,2L,var))
  b <- n * var(colMeans(halves))
  v <- (1-1/n)*w + b/n
  if (!is.finite(w) || w<=0 || !is.finite(v)) return(c(split_rhat=NA_real_,ess=NA_real_))
  acv <- vapply(seq_len(ncol(halves)), function(k)
    as.numeric(acf(halves[,k], plot=FALSE, lag.max=n-1L, type="covariance")$acf), numeric(n))
  rho <- 1 - (w - rowMeans(acv))/v
  rho[1] <- 1
  pairs <- colSums(matrix(rho, nrow=2L))
  first <- which(pairs <= 0)
  if (length(first)) pairs <- pairs[seq_len(first[1]-1L)]
  tau <- max(1, -1 + 2*sum(cummin(pairs)))
  c(split_rhat=sqrt(v/w), ess=length(x)/tau)
}
stats_row <- function(x) c(mean=mean(x), sd=sd(x),
                           low=unname(quantile(x,.025)), high=unname(quantile(x,.975)))
sigma <- exp(draws[,"log_sigma"])
icc <- sigma^2/(sigma^2+pi^2/3)
summ <- t(apply(cbind(draws, sigma=sigma, ICC=icc),2L,
                 function(x) c(stats_row(x),describe_chain(x))))
summ <- data.frame(parameter=rownames(summ),summ, row.names=NULL)
summ$review <- with(summ,!is.finite(split_rhat) | split_rhat >= 1.01 | !is.finite(ess) | ess < 400)
write_out(summ,"M4H/parameter_diagnostics.csv")
if (any(summ$review) || any(chain_diag$n_abs_energy_over_100>0L))
  warning("Review convergence and integration errors before interpreting any estimates.")
B <- nrow(draws)
N <- dat$n
Y <- dat$y
G <- nrow(N)
J <- ncol(N)
b <- cbind(0, draws[,2:6,drop=FALSE])
pi0 <- plogis(draws[,1]+b)
ranks <- t(apply(-pi0,1L,rank,ties.method="first"))
rank_prob <- t(vapply(1:J, function(j) tabulate(ranks[,j],nbins=J)/B, numeric(J)))
colnames(rank_prob) <- paste0("rank_",1:J)
entropy <- apply(rank_prob,1L,function(v) -sum(v[v>0]*log(v[v>0])))
summary_matrix <- function(x, stem) {
  a <- t(apply(x,2L,stats_row))
  colnames(a) <- paste0(stem,colnames(a))
  a
}
report <- data.frame(item=colnames(N), summary_matrix(pi0,"probability_u0_"),
                     summary_matrix(exp(b),"OR_vs_R7_"), rank_prob, entropy_nats=entropy,
                     row.names=NULL)
write_out(report,"M4G/posterior_items.csv")
# Conditional posterior predictive check for the 300 observed cells, including
# the fitted country intercept in each draw. Does not test within-person dependence.
set.seed(20261230L)
pp <- etas <- matrix(0, nrow=B, ncol=G*J)
deviance_obs <- deviance_rep <- numeric(B)
for (h in seq_len(B)) {
  p <- plogis(matrix(rep(draws[h,1]+b[h,], each=G),G,J) + draws[h,6L+seq_len(G)])
  mu <- N*p
  vp <- pmax(N*p*(1-p), 1e-10)
  counts <- matrix(rbinom(G*J, size=N, prob=p), G,J)
  deviance_obs[h] <- sum((Y-mu)^2/vp)
  deviance_rep[h] <- sum((counts-mu)^2/vp)
  pp[h,] <- c(counts)
  etas[h,] <- c(p)
}
qs <- apply(pp,2L,quantile,probs=c(.025,.975))
cells <- data.frame(country=rep(rownames(N),J), item=rep(colnames(N),each=G),
                    valid_n=c(N), observed_n=c(Y), fitted_pct=100*colMeans(etas),
                    predictive_low=qs[1,], predictive_high=qs[2,],
                    outside=c(Y)<qs[1,] | c(Y)>qs[2,], row.names=NULL)
write_out(cells,"M4H/predictive_cells.csv")
write_out(data.frame(draws=B, cells=G*J, cells_outside=sum(cells$outside),
                     parameter_flags=sum(summ$review),
                     posterior_predictive_tail=mean(deviance_rep>=deviance_obs)),
          "M4H/predictive_summary.csv")
