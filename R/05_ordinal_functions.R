# Shared numerical functions for M4E and M4F. No records are read here.
llm_items <- paste0("R", 7:12)
ipairs <- combn(6L, 2L)
pair_ids <- paste(llm_items[ipairs[1, ]], llm_items[ipairs[2, ]], sep = "_")
partner <- vapply(1:6, function(j) colSums(ipairs == j) > 0, logical(15))
colnames(partner) <- llm_items

responses <- function(d) {
  x <- as.matrix(d[, llm_items])
  stopifnot(is.numeric(x), all(x[!is.na(x)] %in% 1:4), !anyNA(d$Country),
            all(rowSums(!is.na(x)) > 0))
  x
}

# The lower and higher R numbers are the row and column items respectively.
counts4 <- function(x, j, k) {
  # tabulate ignores NA, so both items must be observed.
  matrix(tabulate(x[, j] + 4L * (x[, k] - 1L), 16L), 4L, 4L)
}
binary_counts <- function(t4) {
  u <- cbind(c(1, 1, 0, 0), c(0, 0, 1, 1))
  t(u) %*% t4 %*% u
}
pair_matrix <- function(r) {
  a <- diag(6)
  dimnames(a) <- list(llm_items, llm_items)
  a[t(ipairs)] <- r
  a[t(ipairs[2:1, ])] <- r
  a
}
matrix_out <- function(a, file) {
  write_out(data.frame(Item = rownames(a), a, row.names = NULL, check.names = FALSE), file)
}
# Gauss-Legendre nodes and weights via the symmetric tridiagonal Jacobi matrix.
gl <- local({
  n <- 48L
  j <- seq_len(n - 1L)
  a <- matrix(0, n, n)
  a[cbind(j, j + 1L)] <- j / sqrt(4 * j^2 - 1)
  e <- eigen(a + t(a), symmetric = TRUE)
  list(node = (e$values + 1) / 2, w = e$vectors[1, ]^2)
})
# Integrate the bivariate normal density at the thresholds from independence
# to rho. A separate direct conditional-normal integral checks the result.
cdf_factory <- function(a, b) {
  ab <- as.vector(outer(a, b))
  ss <- as.vector(outer(a^2, b^2, "+"))
  base <- outer(pnorm(a), pnorm(b))
  function(rho) {
    u <- rho * gl$node
    den <- 1 - u^2
    v <- exp(outer(ab, u / den) - outer(ss, .5 / den))
    base + matrix(v %*% (gl$w / sqrt(den)), length(a), length(b)) * rho / (2 * pi)
  }
}
direct_cdf <- function(a, b, rho) {
  outer(a, b, Vectorize(function(aa, bb) {
    integrate(function(x) dnorm(x) * pnorm((bb - rho*x)/sqrt(1 - rho^2)),
              -Inf, aa, rel.tol = 1e-10, abs.tol = 1e-11)$value
  }))
}
cutpoints <- function(m) {
  if (any(m <= 0)) stop("An item category is absent. Review its substantive meaning before combining categories.")
  qnorm(head(cumsum(m), -1) / sum(m))
}
ordinal_fit <- function(tab, check = FALSE) {
  a <- cutpoints(rowSums(tab))
  b <- cutpoints(colSums(tab))
  F2 <- cdf_factory(a, b)
  F <- matrix(0, 5L, 5L)
  F[5L, 2:5] <- c(pnorm(b), 1)
  F[2:4, 5L] <- pnorm(a)
  nz <- tab > 0
  mass <- function(G) {
    F[2:4, 2:4] <- G
    F[-1, -1] - F[-5, -1] - F[-1, -5] + F[-5, -5]
  }
  nll <- function(r) {
    p <- mass(F2(r))[nz]
    if (any(p <= 0)) return(1e50)
    -sum(tab[nz] * log(p))
  }
  r <- optimize(nll, c(-.999, .999), tol = 1e-9)$minimum
  if (abs(r) >= .99899) stop("Boundary ordinal estimate. Inspect contingency table.")
  if (!check) return(r)
  p <- mass(F2(r))
  err <- max(abs(p - mass(direct_cdf(a, b, r))))
  stopifnot(abs(sum(p) - 1) < 1e-9, err < 1e-8)
  list(r = r, prob = p, error = err, a = a, b = b)
}
tetra_fit <- function(tab2, check = FALSE) {
  a <- cutpoints(rowSums(tab2))
  b <- cutpoints(colSums(tab2))
  q <- tab2[1, 1] / sum(tab2)
  F2 <- cdf_factory(a, b)
  r <- uniroot(function(rho) as.numeric(F2(rho)) - q,
               c(-.999, .999), tol = 1e-9)$root
  if (check) stopifnot(abs(direct_cdf(a, b, r)[1L] - q) < 1e-8)
  r
}

# Check category coverage on the same six-item complete cases used for CFA.
category_counts <- function(z) {
  groups <- split(seq_len(nrow(z)), z$Country)
  do.call(rbind, lapply(names(groups), function(g) {
    ii <- groups[[g]]
    do.call(rbind, lapply(llm_items, function(item) {
      data.frame(Country = g, Item = item, Score = 1:4, Count = tabulate(z[[item]][ii], 4),
                 Complete = length(ii))
    }))
  }))
}
