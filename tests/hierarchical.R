source("R/08h_prediction.R")
hh_compile()
# Source the model first. This check uses only synthetic responses and base R.
local({
  items <- paste0("R", 7:12)
  masks <- c(list(integer()), as.list(1:6), combn(6, 2, simplify=FALSE))
  n <- 2L * length(masks)
  d <- data.frame(ID=seq_len(n), Country=rep(c("B", "A"), n/2))
  k <- seq_len(6*n)
  x <- matrix(1L + (k + k %/% 7L + k %/% 13L) %% 4L, n, 6L)
  for (i in seq_len(n)) x[i, masks[[(i+1L) %/% 2L]]] <- NA_integer_
  d[items] <- x
  d <- rbind(d, transform(d[2:3, ], ID=n+1:2))  # repeated response patterns

  stopifnot(identical(as.matrix(strong_items(d)[items])>=3,as.matrix(d[items])==4))
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  masks_test <- outer(4:6,1:6,">=")
  pr <- matrix(1/64,1,64)
  stopifnot(all(event_probability(pr,pat,rep(1L,3),masks_test)==c(1/16,6/32,22/64)))
  pr[] <- 0
  pr[1,c(1,64)] <- .5
  stopifnot(all(event_probability(pr,pat,rep(1L,3),masks_test)==.5))

  # Direct integration for each person, with no pattern grouping or quadrature grid.
  reference <- function(th, data=d) {
    mu <- th[1:6]
    s <- exp(th[7:9])
    eta <- matrix(th[-(1:9)], ncol=6)
    V <- matrix(s[1]^2, 6, 6) + diag(s[2]^2, 6)
    e <- sweep(eta, 2, mu)
    lp <- sum(dnorm(mu, 0, 2.5, log=TRUE)) +
      sum(log(2) + dnorm(s, 0, c(1, 1, 2), log=TRUE) + th[7:9]) -
      (nrow(e) * (6*log(2*pi) + as.numeric(determinant(V)$modulus)) +
       sum((e %*% solve(V)) * e))/2
    country <- as.integer(factor(data$Country))
    sign <- 2 * (as.matrix(data[items]) >= 3) - 1
    ll <- vapply(seq_len(nrow(data)), function(i) {
      ok <- which(!is.na(sign[i, ]))
      f <- function(z) {
        p <- dnorm(z)
        for (j in ok) p <- p * plogis(sign[i,j] * (eta[country[i],j] + s[3]*z))
        p
      }
      log(integrate(f, -Inf, Inf, rel.tol=1e-11, abs.tol=1e-14)$value)
    }, numeric(1))
    -lp - sum(ll)
  }

  th <- c(-.4, .1, .6, .2, -.8, .3, log(c(.55, .32, .85)),
          -.7, -.2, .1, .6, .2, .7, -.1, .4, -1, -.55, .3, .9)
  alt <- th + .14 * cos(seq_along(th))
  target <- hh_target(hh_data(d))
  value <- function(t) target(t)$value
  fd <- function(f) vapply(seq_along(th), function(j) {
    h <- (seq_along(th) == j) * 1e-5
    (f(th+h) - f(th-h)) / 2e-5
  }, numeric(1))
  g <- as.numeric(target(th)$grad)
  stopifnot(length(g) == length(th))
  errors <- c(delta=abs((value(alt)-value(th)) - (reference(alt)-reference(th))),
              gradient=max(abs(g-fd(reference))), internal=max(abs(g-fd(value))))
  print(errors)
  stopifnot(all(is.finite(errors)), all(errors < 1e-5))

  # Each country has one low and one high response per item in both datasets.
  clustered <- d[1:4, ]
  clustered[items] <- matrix(c(1L, 1L, 4L, 4L), 4L, 6L)
  mixed <- clustered
  mixed[items[c(2,4,6)]] <- 5L - mixed[items[c(2,4,6)]]
  score <- function(z) hh_target(hh_data(z))(th)$value
  gap <- score(mixed) - score(clustered)
  stopifnot(gap > 0, abs(gap - (reference(th, mixed)-reference(th, clustered))) < 1e-5)
  message("Posterior differences, gradients and within-person dependence verified.")
})
