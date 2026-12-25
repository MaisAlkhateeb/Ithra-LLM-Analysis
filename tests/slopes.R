# Rscript --vanilla tests/slopes.R from the project root. Synthetic data only.
source("R/07k_slopes.R")
iv3_compile()
local({
  masks <- c(list(integer()), as.list(1:6), combn(6,2,simplify=FALSE))
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  # Include every allowed missingness pattern, repeated observations,
  # two extreme uniform responses and a group with no observed participants.
  y <- pat[1L+((0:21)*17L)%%64L,]==1L
  for (i in seq_along(masks)) y[i,masks[[i]]] <- NA
  y <- rbind(y,y[c(2,7,11),],rep(TRUE,6))
  idx <- c(rep(c(1L,3L,4L),length.out=22),3L,1L,3L,4L)
  J <- 4L
  dat <- iv3_groups(y,idx,J)
  rev_ix <- rev(seq_len(nrow(y)))
  stopifnot(identical(dat,iv3_groups(y[rev_ix,],idx[rev_ix],J)),
            inherits(try(iv3_groups(matrix(NA,1,6),1,1),silent=TRUE),"try-error"))
  eta <- matrix(1.2*sin(seq_len(J*6)),J)
  a <- c(.62,.81,1.15,1.6,.95,1.3)
  sigma <- 1.64
  theta <- c(log(sigma),c(eta),log(a))
  # Direct adaptive integration of each person's observed responses. This
  # reference uses neither pattern grouping nor the compiled normal grid.
  prob <- function(r,e,s,b) {
    ok <- which(!is.na(r))
    sign <- 2*r-1
    integrand <- function(z) {
      p <- dnorm(z)
      for (j in ok) p <- p*plogis(sign[j]*(e[j]+s*b[j]*z))
      p
    }
    integrate(integrand,-Inf,Inf,rel.tol=1e-11,abs.tol=1e-14)$value
  }
  reference <- function(th) {
    E <- matrix(th[1L+seq_len(J*6)],J)
    sum(vapply(seq_len(nrow(y)),function(i)
      log(prob(y[i,],E[idx[i],],exp(th[1]),exp(tail(th,6)))),numeric(1)))
  }
  calc <- iv3_ll(eta,dat,sigma,a)
  fd <- vapply(seq_along(theta),function(j) {
    delta <- (seq_along(theta)==j)*1e-5
    (reference(theta+delta)-reference(theta-delta))/2e-5
  },numeric(1))
  errors <- c(loglik=abs(calc[1]-reference(theta)),
              gradient=max(abs(calc[-1]-fd)),
              grid=max(abs(calc-iv3_ll(eta,dat,sigma,a,.16))))
  stopifnot(length(calc)==2L+J*6L+6L, errors[1]<1e-9,errors[2]<1e-7,errors[3]<1e-9,
            all(matrix(calc[2L+seq_len(J*6L)],J)[2,]==0))
  # The probability routine must honor arbitrarily ordered binary patterns,
  # including for a group with no training data.
  pat <- pat[order((1:64*19)%%64),]
  P <- iv3_probs(eta,sigma,a,pat)
  direct <- vapply(seq_len(nrow(pat)),function(k)
    apply(eta,1,function(e) prob(pat[k,],e,sigma,a)),numeric(J))
  errors <- c(errors,patterns=max(abs(P-direct)))
  stopifnot(identical(dim(P),c(J,64L)),all(P>=0),max(abs(rowSums(P)-1))<1e-11,
            errors[4]<1e-10)
  # The shared normal participant effect gives a likelihood invariant
  # to reciprocal changes to sigma and all item loadings.
  stopifnot(max(abs(P-iv3_probs(eta,2*sigma,a/2,pat)))<1e-12,
            abs(calc[2]-sum(tail(calc,6)))<1e-10)
  print(errors)
  message("PASS. Grouped discrimination likelihood, numerical gradients, quadrature and all 64 pattern probabilities.")
})
