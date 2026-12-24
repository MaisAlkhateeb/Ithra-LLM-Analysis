# Run from the project root after M4B. Observed ratings only.
source("R/common.R")
source("R/05_ordinal_functions.R")
d <- study()
x <- responses(d)
ok <- complete.cases(x)
x <- x[ok, , drop = FALSE]
freq <- category_counts(data.frame(Country = d$Country[ok], x))
write_out(freq, "M4E/cfa_category_counts.csv")
alpha_raw <- function(y) {
  k <- ncol(y)
  k / (k - 1) * (1 - sum(apply(y, 2, var)) / var(rowSums(y)))
}
rest <- vapply(1:6, function(j) cor(x[, j], rowSums(x) - x[, j]), numeric(1))
dropped <- vapply(1:6, function(j) alpha_raw(x[, -j]), numeric(1))
getR <- function(y, check = FALSE) {
  r <- apply(ipairs, 2, function(idx) {
    fit <- ordinal_fit(counts4(y, idx[1], idx[2]), check)
    if (check) fit$r else fit
  })
  pair_matrix(r)
}
R <- getR(x, TRUE)
ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
if (min(ev) <= 0) stop("Nonpositive complete-case polychoric matrix. Inspect before fitting.")
matrix_out(R, "M4E/complete_polychoric.csv")
# One-factor MINRES minimises the sum of squared off-diagonal residuals.
resid15 <- function(l) (R - tcrossprod(l))[upper.tri(R)]
fit <- optim(rep(.7, 6), function(l) sum(resid15(l)^2), method = "L-BFGS-B",
             lower = -.999999, upper = .999999, control = list(factr = 1e4, ndeps = rep(1e-5, 6)))
stopifnot(fit$convergence == 0, max(abs(fit$par)) < .99999)
lambda <- fit$par * sign(sum(fit$par))
omega <- sum(lambda)^2 / (sum(lambda)^2 + sum(1 - lambda^2))
residual <- R - tcrossprod(lambda)
diag(residual) <- NA_real_
matrix_out(residual, "M4E/off_diagonal_residuals.csv")
write_out(data.frame(Eligible = nrow(d), Complete = nrow(x), Countries = length(unique(d$Country[ok])),
                     Raw_alpha = alpha_raw(x), Latent_omega = omega, RMSR = sqrt(mean(resid15(lambda)^2))),
          "M4E/reliability.csv")
write_out(data.frame(Item = llm_items, Item_rest_r = rest, Alpha_if_removed = dropped,
                     Loading = lambda, Residual_variance = 1 - lambda^2), "M4E/item_diagnostics.csv")
by_country <- lapply(split(seq_len(nrow(x)), d$Country[ok]), function(i) {
  data.frame(Country = d$Country[ok][i[1]], Complete = length(i), Raw_alpha = alpha_raw(x[i, ]))
})
write_out(do.call(rbind, by_country), "M4E/country_alpha.csv")
# Permutation parallel analysis of the full ordinal correlation matrix.
# Preserve each item marginal exactly. Do not reuse the observed pair associations.
set.seed(20261224)
B <- 500L
null <- replicate(B, {
  y <- vapply(1:6, function(j) x[sample.int(nrow(x)), j], numeric(nrow(x)))
  eigen(getR(y), symmetric = TRUE, only.values = TRUE)$values
})
cut <- apply(null, 1, quantile, probs = .95, names = FALSE)
write_out(data.frame(Rank = 1:6, Eigenvalue = ev, Null_P95 = cut, Above_P95 = ev > cut, Permutations = B),
          "M4E/parallel_analysis.csv")
message("M4E complete. Latent omega assumes one unit-variance factor, unit-variance underlying responses and uncorrelated errors. Cross-country equivalence requires further checks.")
