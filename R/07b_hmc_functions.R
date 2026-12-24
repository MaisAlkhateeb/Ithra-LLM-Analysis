# Section 2.14. Centered random intercept u[c], with t = log(sigma).
# After collapsing observed binary outcomes to country-by-item sufficient
# statistics, the parameter vector has 6 + C + 1 entries.
hmc_cells <- function(d) {
  X <- as.matrix(d[paste0("R", 7:12)])
  cc <- factor(d$Country)
  n <- rowsum(1L * !is.na(X), cc)
  y <- rowsum(1L * (X >= 3), cc, na.rm=TRUE)
  stopifnot(all(y >= 0 & y <= n), all(n > 0), ncol(n)==6)
  list(n=n, y=y)
}
hmc_target <- function(dat) {
  N <- dat$n
  Y <- dat$y
  G <- nrow(N)
  K <- G+7L
  iu <- 6L+seq_len(G)
  item_prec <- c(1/2.5^2, rep(1/1.5^2, 5))
  force(N)
  force(Y)
  function(th) {
    if (any(!is.finite(th)) || abs(th[K]) > 350)
      return(list(value=Inf, grad=rep(NA_real_, K)))
    u <- th[iu]
    t <- th[K]
    s2 <- exp(2*t)
    z2 <- sum(u*u)/s2
    if (!is.finite(z2)) return(list(value=Inf, grad=rep(NA_real_, K)))
    b <- th[1:6]
    eta <- matrix(rep(b[1]+c(0,b[-1]), each=G), G, 6) + u
    # Stable Bernoulli negative log likelihood, up to a constant.
    nll <- sum(N * (pmax(eta,0) + log1p(exp(-abs(eta)))) - Y * eta)
    # u|sigma contributes G*t, and the exp(t) Jacobian subtracts t.
    potential <- nll + sum(b*b*item_prec)/2 + (G-1)*t + (z2+s2)/2
    r <- N * plogis(eta) - Y
    grad <- c(sum(r), colSums(r)[-1]) + item_prec*b
    list(value=potential, grad=c(grad, rowSums(r)+u/s2, (G-1)+s2-z2))
  }
}
hmc_init <- function(dat) {
  fn <- hmc_target(dat)
  N <- dat$n
  Y <- dat$y
  G <- nrow(N)
  K <- G+7L
  b <- qlogis((colSums(Y)+.5)/(colSums(N)+1))
  u <- rowMeans(qlogis((Y+.5)/(N+1))) - mean(b)
  q <- c(b[1], b[-1]-b[1], u, log(max(sd(u), .05)))
  # Bounds affect only the numerical pilot. HMC has no such bounds.
  mode <- optim(q, function(th) fn(th)$value, function(th) fn(th)$grad,
                method="L-BFGS-B", lower=c(rep(-Inf,K-1L),-6),
                upper=c(rep(Inf,K-1L),3), control=list(maxit=1500L, factr=1))
  if (mode$convergence != 0L || mode$par[K] < -5.99 || mode$par[K] > 2.99)
    stop("Pilot failed. Inspect the binomial cells and the country scale.")
  q <- mode$par
  # Numerical gradient check away from the optimum.
  test <- q + .01 * sin(seq_len(K))
  fd <- vapply(seq_len(K), function(j) {
    e <- (seq_len(K)==j)*1e-5
    (fn(test+e)$value - fn(test-e)$value)/2e-5
  }, numeric(1))
  err <- max(abs(fd - fn(test)$grad))
  if (err > 1e-4) stop("Gradient check failed.")
  H <- optimHess(q, function(th) fn(th)$value, function(th) fn(th)$grad)
  L <- backsolve(chol(H), diag(K))
  stopifnot(max(abs(crossprod(L, H %*% L) - diag(K))) < 1e-5)
  # In the whitened coordinates z a standard Gaussian momentum is appropriate.
  whiten <- function(z) {
    a <- fn(q + drop(L %*% z))
    list(value=a$value, grad=drop(crossprod(L, a$grad)))
  }
  list(center=q, L=L, target=whiten, error=err)
}
hmc_chain <- function(init, seed, warmup=2000L, retained=2000L) {
  set.seed(seed)
  fn <- init$target
  K <- length(init$center)
  z <- rnorm(K, sd=.8)
  now <- fn(z)
  eps <- .15
  stats <- matrix(NA_real_, nrow=warmup+retained, ncol=5L,
                  dimnames=list(NULL, c("step_size","steps","delta_H","accept_prob","accepted")))
  samples <- matrix(NA_real_, retained, K)
  for (i in seq_len(warmup+retained)) {
    r <- rnorm(K)
    H0 <- now$value + sum(r*r)/2
    p <- r - .5 * eps * now$grad
    trial <- z
    J <- sample.int(13L,1L) + 7L
    for (j in seq_len(J)) {
      trial <- trial + eps * p
      nxt <- fn(trial)
      if (!is.finite(nxt$value) || any(!is.finite(nxt$grad))) break
      p <- p - (if (j == J) .5 else 1) * eps * nxt$grad
    }
    delta <- nxt$value + sum(p*p)/2 - H0
    if (!is.finite(delta) || any(!is.finite(nxt$grad))) delta <- Inf
    prob <- exp(min(0, -delta))
    accepted <- runif(1L) < prob
    if (accepted) {
      z <- trial
      now <- nxt
    }
    stats[i,] <- c(eps, J, delta, prob, as.integer(accepted))
    if (i <= warmup) {
      # Diminishing gain. Adaptation ends completely before storing draws.
      eps <- max(.0001, min(1.25, eps * exp(2*(prob-.8)/(20+i)^.6)))
    } else {
      samples[i-warmup,] <- init$center + drop(init$L %*% z)
    }
  }
  list(draws=samples, diagnostics=stats, seed=seed, warmup=warmup)
}
