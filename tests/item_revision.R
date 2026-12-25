# Run after tests/slopes.R or stand-alone from the project root.
source("R/08k_item_revision.R")
hh_compile()
if(!exists("iv3_kernel")) iv3_compile()
local({
  masks <- c(list(integer()),as.list(1:6),combn(6,2,simplify=FALSE))
  x <- matrix(1+seq_len(6*44)%%4,44,6)
  for(i in 1:44) x[i,masks[[(i+1)%/%2]]] <- NA
  d <- data.frame(ID=1:44,Country=rep(c("B","A"),22),Valid=rowSums(!is.na(x)))
  d[items] <- x
  stopifnot(max(abs(crossprod(iv_C)-diag(5)))<1e-12,max(abs(colSums(iv_C)))<1e-12)
  for(endpoint in c("1A","1B")) {
    dd <- if(endpoint=="1A") d else strong_items(d)
    orig <- hh_data(dd)
    th <- c(sin(1:6),log(c(.7,.3,1.8)),cos(1:12))
    ref <- hh_target(orig)(th)
    for(version in c("v2","v3")) {
      dat <- iv_data(d,endpoint,version)
      fn <- iv_target(dat)
      q <- c(th,0,0,if(version=="v3") rep(0,5))
      est <- fn(q)
      # Both extensions nest the original when the new coefficients are zero.
      stopifnot(abs(ref$value-est$value)<1e-8,
        max(abs(ref$grad-est$grad[seq_along(th)]))<1e-8)
      q <- q+.09*sin(seq_along(q))
      fd <- vapply(seq_along(q),function(j) {
        delta <- (j==seq_along(q))*1e-5
        (fn(q+delta)$value-fn(q-delta)$value)/2e-5
      },numeric(1))
      stopifnot(max(abs(fd-fn(q)$grad))<1e-6)
      gen <- iv_distribution(dat,matrix(q,1))
      P <- gen(1)
      score <- iv_predict(d,P,endpoint)
      # Recompute the observed likelihood without grouping missing patterns.
      b <- q[22:23]
      a <- if(version=="v2") rep(1,6) else exp(drop(iv_C%*%tail(q,5)))
      for(i in 1:nrow(d)) {
        ok <- !is.na(x[i,])
        sign <- 2*(x[i,ok]>=if(endpoint=="1A") 3 else 4)-1
        eta <- matrix(q[10:21],2)[as.integer(factor(d$Country))[i],ok]+c(b,0)[sum(ok)-3]
        joint <- integrate(function(z) {
          p <- dnorm(z)
          for(j in seq_along(eta)) p <- p*plogis(sign[j]*(eta[j]+exp(q[9])*z*a[ok][j]))
          p
        },-Inf,Inf,rel.tol=1e-10)$value
        stopifnot(abs(log(joint)-score$logp[i])<1e-8)
      }
    }
  }
  # Uniform joint law gives a closed-form reference for both partial groups.
  P <- array(1/64,c(2,64,3),dimnames=list(c("A","B"),NULL,NULL))
  z <- iv_predict(d,P,"1A")
  stopifnot(all(z$event==c(1/16,6/32,22/64)[d$Valid-3]))
  a <- tempfile()
  dir.create(a)
  pc <- iv_ppc(d,function(i) P,8L,a,"1A","v2")
  bins <- read.csv(file.path(a,"predictive_counts.csv"))
  stopifnot(pc$count_bins==18L,pc$cells==12,pc$pairs==15L,
    all(abs(bins$fitted_n-as.numeric(table(d$Valid))[bins$answered-3]*
           dbinom(bins$endorsed,bins$answered,.5))<1e-10))
  message("PASS. Both outcomes, both versions, 22 response masks, nested models, joint predictions and gradients.")
})
