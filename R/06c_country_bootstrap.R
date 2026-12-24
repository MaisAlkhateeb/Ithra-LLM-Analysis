# Optional long stage. This script resamples complete countries, not independent pairs.
# Each selected country's entire 4 x 4 table is copied once per draw, for every pair.
source("R/common.R")
source("R/05_ordinal_functions.R")
d <- study()
x <- responses(d)
ct <- sort(unique(enc2utf8(as.character(d$Country))), method = "radix")
G <- length(ct)
groups <- split(seq_len(nrow(x)), factor(d$Country, levels = ct))
cube <- vapply(groups, function(idx) {
  y <- x[idx, , drop = FALSE]
  as.numeric(apply(ipairs, 2, function(jk) counts4(y, jk[1], jk[2])))
}, numeric(16L * ncol(ipairs)))
stopifnot(G == 50L, sum(lengths(groups)) == nrow(d))
tally <- function(w) {
  tables <- array(cube %*% w, dim = c(4L, 4L, ncol(ipairs)))
  estimates <- apply(tables, 3, function(t4) c(ordinal_fit(t4), tetra_fit(binary_counts(t4))))
  diffs <- estimates %*% (partner / 5 - (!partner) / 10)
  c(estimates[1, ], estimates[2, ], diffs[1, ], diffs[2, ])
}
orig <- tally(rep(1L, G))
B <- 999L
set.seed(20261222)
# Same vector of country multiplicities throughout a replicate.
draws <- replicate(B, tabulate(sample.int(G, G, replace = TRUE), nbins = G))
boot <- matrix(NA_real_, B, length(orig))
for (b in seq_len(B)) {
  boot[b, ] <- tally(draws[, b])
  if (b %% 100L == 0L) message("Country bootstrap ", b, " / ", B)
}
stopifnot(all(is.finite(boot)))
make_table <- function(j, type, method, key) {
  se <- apply(boot[, j], 2, sd)
  ci <- apply(boot[, j], 2, quantile, probs = c(.025, .975), names = FALSE)
  p <- 2 * pt(-abs(orig[j] / se), G - 1)
  data.frame(Quantity = type, Method = method, Target = key, Estimate = orig[j],
             Countries = G, Draws = B, Bootstrap_SE = se, Lower_95 = ci[1, ], Upper_95 = ci[2, ],
             Approx_t = orig[j] / se, df = G - 1, Approx_p = p, Holm = p.adjust(p, method = "holm"),
             row.names = NULL)
}
write_out(rbind(make_table(1:15, "Pair", "Polychoric", pair_ids),
                make_table(16:30, "Pair", "Tetrachoric", pair_ids)),
          "M4F/country_bootstrap_pairs.csv")
write_out(rbind(make_table(31:36, "Contrast", "Polychoric", llm_items),
                make_table(37:42, "Contrast", "Tetrachoric", llm_items)),
          "M4F/country_bootstrap_contrasts.csv")
