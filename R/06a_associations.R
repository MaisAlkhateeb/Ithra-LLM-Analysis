# Observed pairwise analyses. Each pair uses its own two-item denominator.
# The six-item complete-case matrix is used only by M4E.
source("R/common.R")
source("R/05_ordinal_functions.R")
d <- study()
x <- responses(d)
stats <- lapply(seq_along(pair_ids), function(i) {
  jk <- ipairs[, i]
  t4 <- counts4(x, jk[1], jk[2])
  t2 <- binary_counts(t4)
  n <- sum(t4)
  fit <- ordinal_fit(t4, check = TRUE)
  joint <- data.frame(Pair = pair_ids[i], Left = rep(1:4, times = 4),
       Right = rep(1:4, each = 4), Count = c(t4), Valid = n, Proportion = c(t4)/n,
       Fitted_proportion = c(fit$prob), Left_margin = rep(rowSums(t4)/n, 4),
       Right_margin = rep(colSums(t4)/n, each = 4))
  binary <- data.frame(Pair = pair_ids[i], Left = rep(0:1, times = 2),
       Right = rep(0:1, each = 2), Count = c(t2), Valid = n, Proportion = c(t2)/n)
  z <- x[complete.cases(x[, jk]), jk]
  stopifnot(n == nrow(z), sum(t2) == n)
  point <- data.frame(Pair = pair_ids[i], Valid = n, Polychoric = fit$r,
             Tetrachoric = tetra_fit(t2, check = TRUE), Pearson = cor(z[, 1], z[, 2]),
             Spearman = cor(z[, 1], z[, 2], method = "spearman"),
             Max_quadrature_error = fit$error)
  list(point = point, joint = joint, binary = binary)
})
pairs_df <- do.call(rbind, lapply(stats, function(row) row$point))
write_out(pairs_df, "M4F/pair_estimates.csv")
write_out(do.call(rbind, lapply(stats, function(row) row$joint)), "M4F/joint_ordinal.csv")
write_out(do.call(rbind, lapply(stats, function(row) row$binary)), "M4F/joint_binary.csv")
mats <- lapply(pairs_df[, c("Polychoric", "Tetrachoric", "Pearson", "Spearman")], pair_matrix)
for (m in names(mats)) matrix_out(mats[[m]], paste0("M4F/", tolower(m), "_matrix.csv"))
write_out(data.frame(Method = names(mats), Min_eigenvalue = vapply(mats, function(z)
  min(eigen(z, symmetric = TRUE, only.values = TRUE)$values), numeric(1))), "M4F/matrix_checks.csv")
# Descriptive lower-tail comparison. These correlations share participants and
# items. The subset table is not a test using independent observations.
set.seed(20261221)
relative <- function(m) {
  r <- pairs_df[[m]]
  reps <- 10000L
  subsets <- combn(10L, 5L)
  a <- do.call(rbind, lapply(1:6, function(j) {
    key <- partner[, j]
    own <- mean(r[key])
    other <- r[!key]
    all_means <- colMeans(matrix(other[subsets], 5L))
    # Sampling uniformly among all 252 five-element subsets with replacement.
    count <- sum(all_means[sample.int(ncol(subsets), reps, replace = TRUE)] <= own)
    data.frame(Method = m, Item = llm_items[j], Mean_5 = own, Mean_10 = mean(other),
               Difference = own - mean(other), Draws = reps, Hits = count, MC_p = (count + 1)/(reps + 1),
               Subsets = length(all_means), Exact_lower_fraction = mean(all_means <= own))
  }))
  a$MC_Holm <- p.adjust(a$MC_p, "holm")
  a$Exact_Holm <- p.adjust(a$Exact_lower_fraction, "holm")
  a
}
write_out(rbind(relative("Polychoric"), relative("Tetrachoric")), "M4F/relative_integration.csv")
# Editable vector graphic with an independent numeric key for all 15 pairs.
draw_circle <- function() {
  pdf(outpath("M4F/item_associations.pdf"), width = 11, height = 7, family = "Helvetica",
      useDingbats = FALSE, title = "Association between six relational ratings")
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(c(0, 11), c(0, 7))
  ink <- "#12344A"
  teal <- "#066D69"
  accent <- "#A33B17"
  left <- function(x, y, t, size = 1, col = ink, font = 1) text(x, y, t, adj = c(0, .5), cex = size, col = col, font = font)
  left(.40, 6.60, "Associations between the six relational items", 1.58, ink, 2)
  left(.40, 6.20, "Polychoric correlations, using observed ratings from each pair. Wider lines indicate stronger associations.", .89)
  segments(.4, 5.95, 10.6, 5.95, col = "#B6CDCB")
  r <- pairs_df$Polychoric
  a <- pi/2 - (0:5)*pi/3
  center <- c(3.48, 3.22)
  unit <- cbind(cos(a), sin(a))
  xy <- sweep(unit*1.87, 2, center, "+")
  foc <- which(pair_ids == "R9_R12")
  for (i in c(setdiff(order(abs(r)), foc), foc)) {
    jk <- ipairs[, i]
    p <- xy[jk[1], ]
    q <- xy[jk[2], ]
    t <- seq(0, 1, length.out = 80)
    ctrl <- .33*center + .67*(p + q)/2
    curve <- outer((1-t)^2, p) + outer(2*t*(1-t), ctrl) + outer(t^2, q)
    width <- 1.5 + 5*(abs(r[i]) - min(abs(r))) / max(diff(range(abs(r))), .00001)
    lines(curve, col = if(i == foc) accent else "#278681AA", lwd = width)
  }
  for (j in seq_len(6)) {
    pt <- xy[j, ]
    col <- if(j %in% c(3, 6)) accent else ink
    symbols(pt[1], pt[2], circles = .225, inches = FALSE, bg = col, fg = "white", add = TRUE)
    text(pt[1], pt[2], llm_items[j], font = 2, col = "white", cex = .9)
  }
  text(c(3.48, 5.53, 5.67, 3.48, 1.42, 1.40),
       c(5.56, 4.61, 1.83, .87, 1.83, 4.61),
       c("Intimate disclosure", "Human-like interaction", "Feeling less alone",
         "Real-world interaction", "Less need for contact", "Feeling understood"),
       col = ink, cex = .87)
  rect(6.96, 5.43, 10.61, 5.83, border = NA, col = "#E5F1F2")
  left(7.10, 5.63, "Pair", .86, teal, 2)
  text(c(9.08, 10.39), 5.63, c("Valid n", "Correlation"), col = teal, cex = .86, font = 2, adj = c(1, .5))
  for (h in 1:15) {
    i <- order(r, decreasing = TRUE)[h]
    y <- 5.26 - (h-1)*.303
    if(i == foc || h %% 2 == 0) rect(6.96, y-.15, 10.61, y+.15, border = NA, col = if(i == foc) "#FCEBDD" else "#F2F6F8")
    col <- if(i == foc) accent else ink
    f <- if(i == foc) 2 else 1
    left(7.1, y, sub("_", " / ", pair_ids[i]), .85, col, f)
    text(c(9.08, 10.39), y, c(format(pairs_df$Valid[i], big.mark = ","), sprintf("%.3f", r[i])),
         adj = c(1, .5), cex = .85, col = col, font = f)
  }
  left(.40, .39, sprintf("R9 and R12 have %s paired ratings across %d countries. Associations do not establish causation.",
        format(pairs_df$Valid[foc], big.mark = ","), length(unique(d$Country))), .86, accent, 2)
}
draw_circle()
