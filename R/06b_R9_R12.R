# Separate question from a correlation between country prevalence rates.
# Estimate the within-country associations first, then combine on Fisher's z scale.
source("R/common.R")
source("R/05_ordinal_functions.R")
d <- study()
x <- responses(d)
use <- complete.cases(x[, c("R9", "R12")])
x_pair <- x[use, , drop = FALSE]
country <- as.character(d$Country[use])
# A numerical multinomial delta method includes uncertainty in thresholds.
# The familiar 1/(n-3) variance for Pearson r is not assumed for ordinal data.
# Each perturbation transfers a small fraction of mass to one nonempty cell.
estimate <- function(p) {
  v <- 1:4
  a <- sum(rowSums(p) * v)
  b <- sum(colSums(p) * v)
  va <- sum(rowSums(p) * (v - a)^2)
  vb <- sum(colSums(p) * (v - b)^2)
  pearson <- sum(p * outer(v - a, v - b)) / sqrt(va * vb)
  c(Polychoric = ordinal_fit(p), Pearson = pearson)
}
by_country <- function(g) {
  t4 <- counts4(x_pair[country == g, , drop = FALSE], 3, 6)
  n <- sum(t4)
  p <- t4 / n
  r <- estimate(p)
  pos <- which(p > 0)
  influence <- vapply(pos, function(k) {
    h <- min(1e-4, p[k] / 3)
    delta <- -p
    delta[k] <- delta[k] + 1
    (atanh(estimate(p + h*delta)) - atanh(estimate(p - h*delta))) / (2*h)
  }, numeric(2L))
  mu <- c(influence %*% p[pos])
  v <- c((influence - mu)^2 %*% p[pos]) / n
  stopifnot(all(is.finite(v) & v > 0))
  data.frame(Country = g, Paired = n, Method = names(r), r = unname(r), Fisher_z = unname(atanh(r)),
             SE_z = sqrt(v), Lower_95 = unname(tanh(atanh(r) - qnorm(.975)*sqrt(v))),
             Upper_95 = unname(tanh(atanh(r) + qnorm(.975)*sqrt(v))), Empty_cells = sum(t4 == 0))
}
ct <- sort(unique(enc2utf8(country)), method = "radix")
individual <- do.call(rbind, lapply(ct, by_country))
write_out(individual, "M4F/R9_R12_countries.csv")
tall <- counts4(x_pair, 3, 6)
pooled <- estimate(tall/sum(tall))
stopifnot(abs(pooled["Pearson"] - cor(x_pair[, 3], x_pair[, 6])) < 1e-8)
# REML intercept-only random effects on Fisher z, with a modified
# Hartung-Knapp interval (floor on the variance multiplier at one).
combine <- function(m) {
  dat <- individual[individual$Method == m, ]
  z <- dat$Fisher_z
  v <- dat$SE_z^2
  k <- nrow(dat)
  stopifnot(k == length(ct), sum(dat$Paired) == nrow(x_pair), k > 2)
  objective <- function(tau2) {
    w <- 1 / (v + tau2)
    center <- sum(w*z) / sum(w)
    .5 * (sum(log(v + tau2)) + log(sum(w)) + sum(w*(z - center)^2))
  }
  fit <- optimize(objective, c(0, max(1, 10*var(z))), tol = 1e-10)
  tau2 <- if (objective(0) <= fit$objective) 0 else fit$minimum
  w <- 1 / (v + tau2)
  center <- sum(w*z)/sum(w)
  se <- sqrt(max(1, sum(w*(z - center)^2) / (k - 1)) / sum(w))
  width <- qt(.975, k - 1) * se
  pred <- qt(.975, k - 2) * sqrt(tau2 + se^2)
  Q <- sum((z - sum(z/v) / sum(1/v))^2 / v)
  data.frame(Method = m, Countries = k, Paired = sum(dat$Paired), Pooled_respondents = unname(pooled[m]),
      Country_REML = tanh(center), RE_lower_95 = tanh(center - width), RE_upper_95 = tanh(center + width),
      Prediction_lower_95 = tanh(center - pred), Prediction_upper_95 = tanh(center + pred),
      Tau2_z = tau2, Cochran_Q = Q, Heterogeneity_df = k-1, Q_p = pchisq(Q, k-1, lower.tail = FALSE),
      I2_pct = if (Q == 0) 0 else 100 * max(0, 1 - (k - 1) / Q))
}
combined <- rbind(combine("Polychoric"), combine("Pearson"))
write_out(combined, "M4F/R9_R12_pooled_and_REML.csv")
# Country endorsement rates illustrate a separate, ecological association.
prevalence <- do.call(rbind, lapply(ct, function(g) {
  a <- x[d$Country == g, c("R9", "R12")]
  data.frame(Country = g, N_R9 = sum(!is.na(a[, 1])), N_R12 = sum(!is.na(a[, 2])),
             R9_pct = 100*mean(a[, 1] >= 3, na.rm = TRUE), R12_pct = 100*mean(a[, 2] >= 3, na.rm = TRUE))
}))
write_out(prevalence, "M4F/R9_R12_country_rates.csv")
write_out(data.frame(Countries = nrow(prevalence), Correlation_of_country_percentages =
          cor(prevalence$R9_pct, prevalence$R12_pct)), "M4F/R9_R12_ecological.csv")
# The summary interval estimates the mean association. Prediction limits
# also reflect between-country heterogeneity and describe a new country.
forest <- function() {
  a <- individual[individual$Method == "Polychoric", ]
  a <- a[order(a$r, decreasing = TRUE), ]
  k <- nrow(a)
  b <- combined[combined$Method == "Polychoric", ]
  pdf(outpath("M4F/R9_R12_forest.pdf"), width = 8.27, height = 11.69, family = "Helvetica",
      useDingbats = FALSE, title = "R9 and R12 by country")
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(c(-.42, 1.52), c(-7.8, k + 7.7))
  ink <- "#10334C"
  teal <- "#076E6F"
  line <- "#B6CDCB"
  label <- function(y, s, x = -.34, size = .84, font = 1, col = ink, adj = 0)
    text(x, y, s, adj = c(adj, .5), cex = size, font = font, col = col)
  label(k + 5.75, "Feeling less alone and feeling understood", size = 1.42, font = 2)
  label(k + 3.95, sprintf("R9 and R12   /   %s paired responses   /   %d countries   /   Observed ratings",
        format(sum(a$Paired), big.mark = ","), k), size = .89)
  rect(-.35, k+1, 1.43, k+2.55, border = NA, col = "#E2EFF1")
  label(k+1.8, "Country", x = -.32, font = 2)
  label(k+1.8, "Paired n", x = .185, font = 2, adj = 1)
  label(k+1.8, "Polychoric correlation", x = .60, font = 2, adj = .5)
  label(k+1.8, "r   [95% CI]", x = 1.39, font = 2, adj = 1)
  xx <- function(r) .235 + .75*r
  y <- k:1
  rect(-.35, y[y %% 2 == 0]-.49, 1.43, y[y %% 2 == 0]+.49, border = NA, col = "#F3F6F8")
  label(y, a$Country, x = -.32, size = .755)
  label(y, format(a$Paired, big.mark = ","), x = .185, size = .755, adj = 1)
  ticks <- seq(0, 1, .2)
  segments(xx(ticks), .5, xx(ticks), k+.49, col = "#CEDADF", lwd = .65)
  label(-.35, sprintf("%.1f", ticks), x = xx(ticks), adj = .5, size = .75)
  segments(xx(b$Country_REML), .5, xx(b$Country_REML), k+.49, col = "#AA4B2E", lty = 2)
  segments(xx(a$Lower_95), y, xx(a$Upper_95), y, col = teal, lwd = 1.1)
  points(xx(a$r), y, pch = 16, cex = .61, col = ink)
  label(y, sprintf("%.3f  [%.3f, %.3f]", a$r, a$Lower_95, a$Upper_95), x = 1.39, size = .755, adj = 1)
  segments(-.35, -1.15, 1.43, -1.15, col = line)
  label(-2.24, sprintf("Random-effects mean  %.3f   [%.3f, %.3f]        Pooled participants  %.3f",
       b$Country_REML, b$RE_lower_95, b$RE_upper_95, b$Pooled_respondents), size = .90, font = 2, col = teal)
  label(-3.69, sprintf("Between-country heterogeneity   I-squared  %.1f%%      95%% prediction interval  [%.3f, %.3f]",
       b$I2_pct, b$Prediction_lower_95, b$Prediction_upper_95), size = .82)
  label(-5.22, "Dots and bars show country estimates and 95% intervals. The dashed line marks the REML mean.", size = .79)
  label(-6.46, "Only responses to both items contribute. These associations do not establish cross-country equivalence.", size = .79)
}
forest()
