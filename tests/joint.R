# Synthetic data only. Run with Rscript --vanilla tests/joint.R from the root.
source("R/08n_joint.R")
iv4_compile()
local({
  # Enumerate the valid masks by integer bit order, independently of the model.
  bits <- t(vapply(0:63,function(k) as.integer(intToBits(k)[1:6]),integer(6)))
  masks <- which(rowSums(bits)>=4)-1L
  count <- rowSums(bits)
  # Compare the compiled partition function and both derivatives with direct
  # enumeration. Opposing large logits exercise recentering in the kernel.
  eta <- matrix(sin(1:12),2,6)
  eta[2,1] <- 800
  off <- matrix(cos(1:1408),22,64)
  off[,bits[,1]==1] <- off[,bits[,1]==1]-800
  N <- matrix((1:44)%%5,2,22)
  ref <- array(0,c(2,64,22))
  val <- 0
  grad_eta <- eta*0
  grad_off <- off*0
  for(g in 1:2) for(m in seq_along(masks)) {
    use <- bitwAnd(0:63,masks[m])==0:63
    z <- drop(bits[use,] %*% eta[g,])+off[m,use]
    den <- max(z)+log(sum(exp(z-max(z))))
    p <- exp(z-den)
    ref[g,use,m] <- p
    val <- val+N[g,m]*den
    grad_eta[g,] <- grad_eta[g,]+N[g,m]*drop(crossprod(p,bits[use,]))
    grad_off[m,use] <- grad_off[m,use]+N[g,m]*p
  }
  stopifnot(max(abs(iv4_kernel(eta,off,N,TRUE)-c(ref)))<1e-11,
            max(abs(iv4_kernel(eta,off,N,FALSE)-c(val,grad_eta,grad_off)))<1e-9)

  mask <- rep(masks,each=6)
  n <- length(mask)
  set.seed(4327L)
  x <- matrix(sample.int(4L,n*6,replace=TRUE),n,6)
  x[1:2,] <- 4L
  x[3:4,] <- 1L
  x[5:6,] <- 3L
  x[bits[mask+1L,]==0] <- NA_integer_
  d <- data.frame(ID=seq_len(n),Country=rep(c("B","A"),n/2),Valid=rowSums(!is.na(x)))
  d[paste0("R",7:12)] <- x
  # Repeat observations to exercise grouping and unequal frequencies.
  d <- rbind(d,transform(d[c(1,3,3,51,122),],ID=n+1:5))
  mask <- c(mask,mask[c(1,3,3,51,122)])
  x <- as.matrix(d[paste0("R",7:12)])

  for(endpoint in c("1A","1B")) {
    dat <- iv4_data(d,endpoint)
    fn <- iv4_target(dat)
    q <- dat$initial+.08*sin(seq_along(dat$initial))
    alt <- q+.13*cos(seq_along(q))
    fd <- vapply(seq_along(q),function(j) {
      h <- 1e-5*(seq_along(q)==j)
      (fn(q+h)$value-fn(q-h)$value)/2e-5
    },numeric(1))
    grad <- fn(q)$grad
    stopifnot(length(grad)==length(q),all(is.finite(grad)),max(abs(grad-fd))<1e-6)

    draw <- iv4_distribution(dat,rbind(q,alt))
    y <- !is.na(x) & (if(endpoint=="1A") x>=3 else x==4)
    code <- drop(y %*% 2^(0:5))
    country <- match(d$Country,dat$countries)
    check <- function(P) {
      stopifnot(identical(dim(P),c(dat$G,64L,22L)),identical(dimnames(P)[[1]],dat$countries),
        all(is.finite(P)),all(P>=0),max(abs(apply(P,c(1,3),sum)-1))<1e-12)
      for(m in seq_along(masks)) {
        possible <- bitwAnd(0:63,masks[m])==0:63
        stopifnot(all(P[,!possible,m]==0),all(P[,possible,m]>0))
      }
      # DK bits carry no mass. Each observed vector therefore has a unique
      # pattern index, and its probability can be read from the array directly.
      score <- iv_predict(d,P,endpoint)
      direct <- log(P[cbind(country,code+1L,match(mask,masks))])
      stopifnot(max(abs(direct-score$logp))<1e-11)
      for(i in seq_len(nrow(d))) {
        p <- P[country[i],,match(mask[i],masks)]
        k <- sum(y[i,])
        ok <- !is.na(x[i,])
        marginal <- drop(crossprod(p,bits[,ok]))
        stopifnot(abs(score$event[i]-sum(p[count>=4]))<1e-12,
          abs(score$count_logp[i]-log(sum(p[count==k])))<1e-11,
          max(abs(score$brier[i,ok]-(marginal-y[i,ok])^2))<1e-12)
      }
      sum(score$logp)
    }
    # Remove both prior penalties before comparing changes in log likelihood.
    ll <- function(v) iv4_prior(dat,v)$value-fn(v)$value
    change <- check(draw(2L))-check(draw(1L))
    stopifnot(abs(change-(ll(alt)-ll(q)))<1e-8)
  }
  message("PASS. Joint model gradients, likelihood changes and predictions for both outcomes and 22 masks.")
})
