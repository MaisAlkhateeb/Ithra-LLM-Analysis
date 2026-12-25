# Alternative item models. Keep all four original fits unchanged.
source("R/08h_prediction.R")
# Five orthonormal contrasts constrain the geometric mean discrimination to 1.
iv_C <- scale(contr.helmert(6), center=FALSE, scale=sqrt(colSums(contr.helmert(6)^2)))
iv_data <- function(d,endpoint,version) {
  stopifnot(endpoint %in% c("1A","1B"), version %in% c("v2","v3"))
  orig <- hh_data(if(endpoint=="1B") strong_items(d) else d)
  G <- nrow(orig$N)
  y <- as.matrix(d[items]) >= if(endpoint=="1B") 4 else 3
  r <- rowSums(!is.na(y))
  stopifnot(all(d$Valid==r), all(r %in% 4:6), ncol(y)==6L)
  idx <- as.integer(factor(d$Country))+G*(r-4L)
  count <- function(k) vapply(1:6,function(j) tabulate(idx[which(k[,j])],nbins=3*G),integer(3*G))
  hits <- count(y)
  N <- count(!is.na(y))
  reduce <- function(x) rowsum(x,rep(1:G,3))
  stopifnot(all(reduce(hits)==orig$Y),all(reduce(N)==orig$N))
  tab <- orig$group
  # Mask columns are zero-based indexes padded with 6. Each pad adds one
  # rating above the minimum of four. The row index stays zero-based.
  tab[,1] <- tab[,1]+G*rowSums(tab[,3:4,drop=FALSE]==6L)
  tab <- tab[order(tab[,1]),,drop=FALSE]
  storage.mode(tab) <- "integer"
  stopifnot(all(rowsum(tab[,5,drop=FALSE],tab[,1])[,1]==
    tabulate(idx,3*G)[sort(unique(idx))]))
  list(G=G,endpoint=endpoint,version=version,countries=orig$countries,
       N=orig$N,Y=orig$Y,hits=hits,tab=tab,
       groups=if(version=="v3") iv3_groups(y,as.integer(idx),3L*G))
}

iv_target <- function(dat,step=.32) {
  g <- dat$G
  v3 <- dat$version=="v3"
  ie <- 9L+seq_len(6L*g)
  ib <- 9L+6L*g+1:2
  ia <- if(v3) max(ib)+1:5 else integer()
  K <- max(ia,ib)
  bad <- list(value=Inf,grad=rep(NA_real_,K))
  function(th) {
    if (any(!is.finite(th)) || max(abs(th))>80 || th[9]>log(8) ||
        min(th[7:9]) < -25) return(bad)
    mu <- th[1:6]
    s <- exp(th[7:9])
    v <- s*s
    eta <- matrix(th[ie],g,6)
    b <- th[ib]
    h <- rbind(eta+b[1],eta+b[2],eta)
    if (v3) {
      a <- exp(drop(iv_C %*% th[ia]))
      if (!all(is.finite(a)) || s[3]*max(a)>4096*step/10) return(bad)
      ll <- iv3_ll(h,dat$groups,s[3],a,step)
    } else ll <- hh_ll(h,dat$hits,dat$tab,s[3],step)
    if (any(!is.finite(ll))) return(bad)
    d <- matrix(ll[2L+seq_len(18*g)],3*g,6)
    d4 <- d[seq_len(g),,drop=FALSE]
    d5 <- d[g+seq_len(g),,drop=FALSE]
    de <- d4+d5+d[2*g+seq_len(g),,drop=FALSE]
    # Marginal country prior matches hh_target in the original analysis.
    r <- eta-rep(mu,each=g)
    m <- rowMeans(r)
    dev <- r-m
    V <- v[2]+6*v[1]
    q0 <- 6*sum(m*m)/V
    q1 <- sum(dev*dev)/v[2]
    ge <- dev/v[2]+m/V
    prior <- v/c(1,1,4)
    val <- -ll[1]+sum(mu*mu)/12.5+sum(prior)/2-sum(th[7:9])+
      (g*(log(V)+10*th[8])+q0+q1)/2+sum((b/1.5)^2)/2+sum((th[ia]/.35)^2)/2
    gs <- prior-1+c((g-q0)*6*v[1]/V,5*g-q1+(g-q0)*v[2]/V,-ll[2])
    ga <- if(v3) th[ia]/.35^2-drop(crossprod(iv_C,tail(ll,6))) else numeric()
    list(value=val,grad=c(mu/6.25-colSums(ge),gs,c(ge-de),b/1.5^2-c(sum(d4),sum(d5)),ga))
  }
}

iv_pilot <- function(dat) {
  fn <- iv_target(dat)
  v3 <- dat$version=="v3"
  eta <- 1.6*qlogis((dat$Y+.5)/(dat$N+1))
  init <- c(colMeans(eta),log(c(.9,.3,2)),c(eta),0,0,if(v3) rep(0,5))
  K <- length(init)
  lo <- c(rep(-Inf,6),rep(-5,3),rep(-Inf,K-9))
  hi <- c(rep(Inf,6),rep(log(7),3),rep(Inf,K-9))
  # Fix an interaction SD only in the initialization, as in the 1B pilot.
  # This is released before gradients, posterior draws and predictions.
  init[8] <- lo[8] <- hi[8] <- log(if(dat$endpoint=="1A") .32 else .25)
  if(v3) {
    lo[(K-4):K] <- -1
    hi[(K-4):K] <- 1
  }
  fit <- optim(init,function(x) fn(x)$value,function(x) fn(x)$grad,
    method="L-BFGS-B",lower=lo,upper=hi,control=list(factr=100,maxit=4000L))
  q <- fit$par
  if(fit$convergence!=0 || any(q[7:9]<=-4.99) || any(q[7:9]>=log(6.99)))
    stop("Pilot reached a bound or failed to converge.")
  test <- q+.01*sin(seq_len(K))
  exact <- iv_target(dat,.16)(test)
  approx <- fn(test)
  err <- max(abs(exact$grad-approx$grad),abs(exact$value-approx$value))
  fd <- vapply(seq_len(K),function(j) {
    e <- (seq_len(K)==j)*1e-5
    (fn(test+e)$value-fn(test-e)$value)/2e-5
  },numeric(1))
  graderr <- max(abs(fd-approx$grad))
  message("Pilot gradient error ",signif(graderr,4),", integration error ",signif(err,4))
  if (graderr>1e-4 || err>1e-5) stop("Check gradient and quadrature resolution.")
  H <- optimHess(q,function(x) fn(x)$value,function(x) fn(x)$grad)
  H[8,] <- H[,8] <- 0
  H[8,8] <- 10*dat$G
  L <- backsolve(chol(H),diag(K))
  stopifnot(max(abs(crossprod(L,H%*%L)-diag(K)))<1e-5)
  whiten <- function(z) {
    a <- fn(q+drop(L%*%z))
    list(value=a$value,grad=drop(crossprod(L,a$grad)))
  }
  list(center=q,L=L,target=whiten,gradient_error=graderr,grid_error=err)
}

iv_fit <- function(dat,split,folder,workers=1L) {
  g <- dat$G
  stopifnot(split %in% c("full","train"),workers %in% 1:4)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE,mode="0700")
  seeds <- 20270500L+100L*(dat$version=="v3")+20L*(dat$endpoint=="1B")+10L*(split=="train")+1:4
  if(dat$version=="v4") seeds <- seeds+200L
  label <- if(dat$version=="v4") dat$labels else c(paste0("mu_",items),"log_sd_country","log_sd_item_country","log_sd_person",
             c(outer(dat$countries,items,paste,sep="_")),"answered_4","answered_5",
             if(dat$version=="v3") paste0("contrast",1:5))
  spec <- list(version="availability-1",data=dat,seeds=seeds,kept=2000L,warmup=2000L)
  paths <- file.path(folder,paste0("chain_",1:4,".rds"))
  load_chain <- function(k) {
    f <- readRDS(paths[k])
    a <- f$chain
    hh_check_chain(a,spec)
    if (!identical(f$spec,spec) || a$seed!=seeds[k] || a$warmup!=spec$warmup ||
        nrow(a$draws)!=spec$kept || !identical(colnames(a$draws),label) ||
        any(!is.finite(a$draws))) stop("Incompatible or incomplete chain ",k,". Keep separate runs in separate directories.")
    a
  }
  present <- which(file.exists(paths))
  for (k in present) invisible(load_chain(k))
  todo <- setdiff(1:4,present)
  if (length(todo)) {
    p <- if(dat$version=="v4") iv4_pilot(dat) else iv_pilot(dat)
    write.csv(data.frame(gradient_error=p$gradient_error,grid_error=p$grid_error,
                         warmup=spec$warmup,retained=spec$kept,chains=4L),
              file.path(folder,"pilot.csv"),row.names=FALSE)
    fit_one <- function(k) {
      message(dat$endpoint," ",dat$version," ",split," starting chain ",k)
      ch <- hmc_chain(p,seeds[k],warmup=spec$warmup,retained=spec$kept)
      colnames(ch$draws) <- label
      tmp <- tempfile("tmp_chain",tmpdir=folder)
      saveRDS(list(spec=spec,chain=ch),tmp,compress=FALSE)
      stopifnot(!file.exists(paths[k]),file.rename(tmp,paths[k]))
      message("Saved chain ",k)
      TRUE
    }
    ok <- parallel::mclapply(todo,fit_one,mc.cores=min(workers,length(todo)),mc.set.seed=FALSE)
    if (!all(vapply(ok,isTRUE,logical(1)))) stop("A chain failed. Inspect the log, then resume with fit.")
  } else message("Using four saved chains after validating inputs and sampling settings.")
  lapply(1:4,load_chain)
}
