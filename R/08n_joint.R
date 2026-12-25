# Sensitivity analysis. Each participant supplies one multivariate response.
# Condition on the exact mask of answered items and jointly model all observed
# endorsements. Dependence enters through count and pair terms instead of a
# normal respondent intercept. All terms are estimated in a single posterior.
source("R/08k_item_revision.R")
source("R/07l_joint_kernel.R")
source("R/08m_mask_ppc.R")

iv4_data <- function(d,endpoint) {
  x <- as.matrix(d[items])
  ok <- !is.na(x)
  stopifnot(endpoint %in% c("1A","1B"),all(x[ok] %in% 1:4),
            all(rowSums(ok)==d$Valid),all(d$Valid %in% 4:6),!anyNA(d$Country))
  y <- ok & (if(endpoint=="1A") x>=3 else x==4)
  countries <- levels(factor(d$Country))
  G <- length(countries)
  cc <- match(d$Country,countries)
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  masks <- which(rowSums(pat)>=4)-1L
  idx <- match(drop(ok %*% 2^(0:5)),masks)
  k <- drop(y %*% 2^(0:5))
  N <- matrix(as.numeric(tabulate(cc+G*(idx-1),G*22L)),G)
  # Sufficient statistics for the linear part of the log likelihood.
  hits <- rowsum(1*y,cc)
  F <- matrix(0,22L*64L,28L)
  pairs <- combn(6,2)
  H <- contr.helmert(15)
  H <- sweep(H,2,sqrt(colSums(H^2)),"/")
  for (m in seq_along(masks)) {
    keep <- which(bitwAnd(0:63,masks[m])==0:63)
    rows <- m+22L*(keep-1L)
    mask <- pat[1L+masks[m],]
    r <- sum(mask)
    z <- pat[keep,,drop=FALSE]
    total <- rowSums(z)
    if(r<6) F[rows,r-3] <- total
    # Remove the constant and linear components of each count curve.
    j <- switch(as.character(r),"4"=3:5,"5"=6:9,"6"=10:14)
    B <- qr.Q(qr(cbind(1,0:r)),complete=TRUE)[,-(1:2),drop=FALSE]
    F[rows,j] <- B[total+1,,drop=FALSE]
    # Mean pair term is already spanned by the count effects.
    a <- sweep(z,2,mask/2,"-")
    F[rows,15:28] <- (a[,pairs[1,]]*a[,pairs[2,]]) %*% H
  }
  offsets <- drop(crossprod(F,tabulate(idx+22L*k,22L*64L)))
  logits <- .55*qlogis((hits+.5)/(rowsum(1*ok,cc)+1))
  initial <- c(colMeans(logits),log(c(.55,.4)),c(logits),rep(0,28))
  labels <- c(paste0("mu_",items),"log_sd_country","log_sd_item_country",
              c(outer(countries,items,paste,sep="_")),"answered_4","answered_5",
              paste0("count_contrast_",1:12),paste0("pair_contrast_",1:14))
  list(endpoint=endpoint,version="v4",G=G,countries=countries,masks=masks,N=N,
       hits=hits,F=F,offsets=offsets,initial=initial,labels=labels,
       ie=8L+seq_len(6L*G),ib=8L+6L*G+1:28,sd=c(rep(1.5,2),rep(2,12),rep(.5,14)))
}

iv4_prior <- function(dat,q) {
  g <- dat$G
  mu <- q[1:6]
  v <- exp(2*q[7:8])
  eta <- matrix(q[dat$ie],g,6)
  b <- q[dat$ib]
  r <- eta-rep(mu,each=g)
  m <- rowMeans(r)
  dev <- r-m
  V <- v[2]+6*v[1]
  q0 <- 6*sum(m*m)/V
  q1 <- sum(dev*dev)/v[2]
  ge <- dev/v[2]+m/V
  val <- sum(mu*mu)/12.5+sum(v)/2-sum(q[7:8])+
    (g*(log(V)+10*q[8])+q0+q1)/2+sum((b/dat$sd)^2)/2
  gs <- v-1+c((g-q0)*6*v[1]/V,5*g-q1+(g-q0)*v[2]/V)
  list(value=val,grad=c(mu/6.25-colSums(ge),gs,c(ge),b/dat$sd^2))
}

iv4_target <- function(dat) {
  bad <- list(value=Inf,grad=rep(NA_real_,length(dat$initial)))
  last <- 1L+6L*dat$G
  function(q) {
    if(any(!is.finite(q)) || max(abs(q))>80 || min(q[7:8])< -25) return(bad)
    z <- iv4_prior(dat,q)
    b <- q[dat$ib]
    a <- iv4_kernel(matrix(q[dat$ie],dat$G,6),matrix(dat$F%*%b,22L),dat$N,FALSE)
    z$value <- z$value + a[1]-sum(dat$hits*q[dat$ie])-sum(b*dat$offsets)
    z$grad[dat$ie] <- z$grad[dat$ie]+a[1L+seq_along(dat$ie)]-c(dat$hits)
    z$grad[dat$ib] <- z$grad[dat$ib]+drop(crossprod(dat$F,a[last+1:(22*64)]))-dat$offsets
    z
  }
}

iv4_distribution <- function(dat,X) {
  function(i) {
    q <- X[i,]
    p <- iv4_kernel(matrix(q[dat$ie],dat$G,6),matrix(dat$F%*%q[dat$ib],22L),dat$N,TRUE)
    array(p,c(dat$G,64L,22L),dimnames=list(dat$countries,NULL,as.character(dat$masks)))
  }
}

iv4_pilot <- function(dat) {
  fn <- iv4_target(dat)
  K <- length(dat$initial)
  lo <- rep(-Inf,K)
  hi <- rep(Inf,K)
  lo[7:8] <- -5
  hi[7:8] <- log(7)
  # For strong agreement the centred joint mode can collapse a scale to
  # zero. Use fixed scales only to initialize and precondition that fit.
  init <- dat$initial
  fixed <- dat$endpoint=="1B"
  if(fixed) init[7:8] <- lo[7:8] <- hi[7:8] <- log(c(.22,.25))
  fit <- optim(init,function(x) fn(x)$value,function(x) fn(x)$grad,
    method="L-BFGS-B",lower=lo,upper=hi,control=list(factr=1000,maxit=4000L))
  q <- fit$par
  if(fit$convergence!=0 || any(q[7:8]<=-4.99) || any(q[7:8]>=log(6.99)))
    stop("Joint pilot reached a bound or failed to converge.")
  test <- q+.01*sin(seq_len(K))
  fd <- vapply(seq_len(K),function(j) {
    e <- (j==seq_len(K))*1e-5
    (fn(test+e)$value-fn(test-e)$value)/2e-5
  },numeric(1))
  err <- max(abs(fd-fn(test)$grad))
  message("Joint pilot gradient error ",signif(err,4))
  if(err>1e-4) stop("Check joint gradient.")
  H <- optimHess(q,function(x) fn(x)$value,function(x) fn(x)$grad)
  if(fixed) {
    H[7:8,] <- H[,7:8] <- 0
    H[7:8,7:8] <- diag(c(2,10)*dat$G)
  }
  L <- backsolve(chol(H),diag(K))
  stopifnot(max(abs(crossprod(L,H%*%L)-diag(K)))<1e-5)
  whiten <- function(z) {
    a <- fn(q+drop(L%*%z))
    list(value=a$value,grad=drop(crossprod(L,a$grad)))
  }
  list(center=q,L=L,target=whiten,gradient_error=err,grid_error=NA_real_)
}
