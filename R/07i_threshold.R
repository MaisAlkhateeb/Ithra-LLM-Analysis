# 2A and 2B are separate participant-level binary models. A DK contributes
# no endorsement. Eligibility, answer counts and the split precede fitting.
source("R/07g_validation.R")
source("R/04p_paired.R")

th_data <- function(d,endpoint) {
  stopifnot(endpoint %in% c("2A","2B"), !anyNA(d$ID), !anyDuplicated(d$ID),
            all(d$Valid %in% 4:6),all(d$Valid==rowSums(!is.na(d[items]))))
  d$Weight <- 1  # paired_rows checks this field. No survey weights enter either fit.
  z <- paired_rows(d)
  y <- if (endpoint=="2A") z$Agree else z$Strong
  stopifnot(length(y)==nrow(d), !anyNA(y))
  cc <- factor(d$Country)
  idx <- as.integer(cc)+nlevels(cc)*(d$Valid-4L)
  count <- function(i) matrix(tabulate(i,3L*nlevels(cc)),ncol=3L,
                              dimnames=list(levels(cc),4:6))
  list(endpoint=endpoint,N=count(idx),Y=count(idx[y]))
}

# Country random intercept u ~ N(0,s^2). The alternative adds indicators for
# four and five answered items (six is the reference). The log-s transform
# contributes a Jacobian of s to the half-normal(1) prior density.
th_target <- function(dat,adjusted) {
  G <- nrow(dat$N)
  N <- if (adjusted) dat$N else matrix(rowSums(dat$N),G)
  Y <- if (adjusted) dat$Y else matrix(rowSums(dat$Y),G)
  prec <- c(1/2.5^2,if (adjusted) rep(1/1.5^2,2))
  p <- length(prec)
  K <- p+G+1L
  iu <- p+seq_len(G)
  bad <- list(value=Inf,grad=rep(NA_real_,K))
  function(q) {
    if (any(!is.finite(q)) || abs(q[K])>350) return(bad)
    b <- q[seq_len(p)]
    u <- q[iu]
    v <- exp(2*q[K])
    eta <- u+rep(b[1]+c(b[-1],0),each=G)
    ll <- sum(N*(pmax(eta,0)+log1p(exp(-abs(eta))))-Y*eta)
    z <- sum(u*u)/v
    val <- ll+sum(prec*b*b)/2+(G-1)*q[K]+(z+v)/2
    if (!is.finite(val)) return(bad)
    r <- N*plogis(eta)-Y
    gb <- c(sum(r),if (adjusted) colSums(r)[1:2])+prec*b
    list(value=val,grad=c(gb,rowSums(r)+u/v,G-1+v-z))
  }
}

th_pilot <- function(dat,adjusted) {
  fn <- th_target(dat,adjusted)
  rate <- qlogis((rowSums(dat$Y)+.5)/(rowSums(dat$N)+1))
  init <- c(mean(rate),if (adjusted) c(0,0),rate-mean(rate),log(max(sd(rate),.05)))
  K <- length(init)
  value <- function(q) fn(q)$value
  grad <- function(q) fn(q)$grad
  mode <- optim(init,value,grad,method="L-BFGS-B",lower=c(rep(-Inf,K-1),-6),
                upper=c(rep(Inf,K-1),3),control=list(maxit=1500,factr=1))
  # A line search can stall at machine precision. Retry from the original
  # initialization with a less stringent relative objective tolerance.
  if (mode$convergence==52L)
    mode <- optim(init,value,grad,method="L-BFGS-B",lower=c(rep(-Inf,K-1),-6),
                  upper=c(rep(Inf,K-1),3),control=list(maxit=1500,factr=100))
  q <- mode$par
  if (mode$convergence!=0 || q[K] <= -5.99 || q[K] >= 2.99)
    stop("Threshold pilot failed or reached a scale bound.")
  a <- q+.01*sin(seq_len(K))
  fd <- vapply(seq_len(K),function(j) {
    e <- (seq_len(K)==j)*1e-5
    (value(a+e)-value(a-e))/2e-5
  },numeric(1))
  err <- max(abs(fd-grad(a)))
  if (!is.finite(err) || err>1e-4) stop("Threshold gradient check failed.")
  H <- optimHess(q,value,grad)
  L <- backsolve(chol(H),diag(K))
  stopifnot(max(abs(crossprod(L,H%*%L)-diag(K)))<1e-5)
  target <- function(z) {
    s <- fn(q+drop(L%*%z))
    list(value=s$value,grad=drop(crossprod(L,s$grad)))
  }
  list(center=q,L=L,target=target,error=err)
}

th_fit <- function(dat,split,model,folder,jobs) {
  adjusted <- model=="hierarchical"
  label <- c("intercept",if (adjusted) c("answered_4","answered_5"),
             paste0("country_",rownames(dat$N)),"log_sd_country")
  seeds <- 20270300L+100L*(dat$endpoint=="2B")+20L*(split=="train")+10L*adjusted+1:4
  spec <- list(version="threshold-v1",dat=dat,model=model,split=split,seeds=seeds,
               kept=2000L,warmup=2000L)
  path <- file.path(folder,paste0(split,"_",model,".rds"))
  if (!file.exists(path)) {
    message(dat$endpoint," ",split," ",model,". Sampling four chains.")
    pilot <- th_pilot(dat,adjusted)
    chains <- parallel::mclapply(seeds,function(seed) {
      a <- hmc_chain(pilot,seed,spec$warmup,spec$kept)
      colnames(a$draws) <- label
      a
    },mc.cores=jobs,mc.set.seed=FALSE)
    obj <- list(spec=spec,gradient_error=pilot$error,chains=chains)
  } else {
    message("Checking cached ",dat$endpoint," ",split," ",model)
    obj <- readRDS(path)
  }
  if (!identical(obj$spec,spec) || length(obj$chains)!=4L ||
      !isTRUE(obj$gradient_error<=1e-4)) stop("Invalid or incompatible fit in ",path)
  for (k in 1:4) {
    a <- obj$chains[[k]]
    stopifnot(is.list(a),a$seed==seeds[k],a$warmup==spec$warmup,
              nrow(a$draws)==spec$kept,identical(colnames(a$draws),label),
              all(is.finite(a$draws)),nrow(a$diagnostics)==spec$warmup+spec$kept)
  }
  if (!file.exists(path)) {
    tmp <- tempfile(tmpdir=folder)
    on.exit(unlink(tmp))
    saveRDS(obj,tmp,compress=FALSE)
    stopifnot(!file.exists(path),file.rename(tmp,path))
  }
  obj
}

th_input <- function(endpoint) {
  d <- hh_study()
  s <- hh_split(d)
  stopifnot(!any(s$train$ID %in% s$test$ID))
  a <- lapply(list(full=d,train=s$train,test=s$test),th_data,endpoint=endpoint)
  stopifnot(identical(a$full$N,a$train$N+a$test$N),
            identical(a$full$Y,a$train$Y+a$test$Y),sum(a$full$N)==32787L,
            sum(a$full$Y)==if (endpoint=="2A") 15869L else 4093L)
  a
}

th_draws <- function(fit) do.call(rbind,lapply(fit$chains,function(ch) ch$draws))

th_diagnostics <- function(fit) {
  model <- fit$spec$model
  split <- fit$spec$split
  chains <- do.call(rbind,lapply(1:4,function(i) {
    a <- fit$chains[[i]]
    x <- a$diagnostics[a$warmup+seq_len(nrow(a$draws)),,drop=FALSE]
    e <- x[,"delta_H"]
    data.frame(split,model,chain=i,seed=a$seed,warmup=a$warmup,kept=nrow(x),
      acceptance=mean(x[,"accepted"]),step_size=tail(x[,"step_size"],1),
      max_abs_energy_error=max(abs(e)),n_nonfinite=sum(!is.finite(e)),
      n_abs_energy_over_100=sum(abs(e)>100,na.rm=TRUE))
  }))
  X <- th_draws(fit)
  s <- t(apply(cbind(X,sd_country=exp(X[,"log_sd_country"])),2,function(v) {
    x <- matrix(v,ncol=4)
    c(mean=mean(v),sd=sd(v),low=unname(quantile(v,.025)),high=unname(quantile(v,.975)),
      rhat=posterior::rhat(x),ess_bulk=posterior::ess_bulk(x),ess_tail=posterior::ess_tail(x))
  }))
  z <- data.frame(split,model,parameter=rownames(s),s,row.names=NULL)
  z$review <- with(z,!is.finite(rhat+ess_bulk+ess_tail) | rhat>=1.01 |
                     ess_bulk<400 | ess_tail<400)
  diag <- data.frame(split,model,draws=nrow(X),max_rhat=max(z$rhat),
    min_bulk_ess=min(z$ess_bulk),min_tail_ess=min(z$ess_tail),parameter_flags=sum(z$review),
    energy_flags=sum(chains$n_nonfinite+chains$n_abs_energy_over_100),
    gradient_error=fit$gradient_error)
  list(diagnostics=diag,parameter_diagnostics=z,chain_diagnostics=chains)
}

# Rows follow c(N), i.e. countries vary fastest within 4, 5, 6 answers.
th_prob <- function(fit) {
  X <- th_draws(fit)
  u <- X[,paste0("country_",rownames(fit$spec$dat$N)),drop=FALSE]+X[,"intercept"]
  a <- if (fit$spec$model=="hierarchical") X[,c("answered_4","answered_5")] else
       matrix(0,nrow(X),2)
  plogis(t(cbind(u+a[,1],u+a[,2],u)))
}

# Conditional replication for the observed country and answer-count mix.
# Both models are checked on identical, nonempty country-by-availability cells.
th_predict <- function(fit) {
  dat <- fit$spec$dat
  model <- fit$spec$model
  set.seed(fit$spec$seeds[1]+5L)
  ix <- which(dat$N>0,arr.ind=TRUE)
  N <- dat$N[ix]
  Y <- dat$Y[ix]
  p <- th_prob(fit)[c(dat$N)>0,,drop=FALSE]
  mu <- p*N
  rep_y <- matrix(rbinom(length(p),N,p),nrow(p))
  v <- pmax(mu*(1-p),1e-10)
  obs <- colSums((Y-mu)^2/v)
  sim <- colSums((rep_y-mu)^2/v)
  report <- function(group,keys) {
    total <- function(x) rowsum(x,group,reorder=FALSE)
    n <- c(total(N))
    y <- c(total(Y))
    rate <- 100*total(mu)/n
    pr <- total(rep_y)
    lo <- apply(pr,1,quantile,.025,type=1)
    hi <- apply(pr,1,quantile,.975,type=1)
    data.frame(model,keys,participants=n,observed_n=y,observed_pct=100*y/n,
      fitted_pct=rowMeans(rate),fitted_low_pct=apply(rate,1,quantile,.025),
      fitted_high_pct=apply(rate,1,quantile,.975),predictive_low=lo,predictive_high=hi,
      outside=y<lo | y>hi,row.names=NULL)
  }
  country <- rownames(dat$N)[ix[,1]]
  answered <- ix[,2]+3L
  cells <- report(seq_along(N),data.frame(country,answered))
  countries <- report(country,data.frame(country=unique(country)))
  groups <- report(answered,data.frame(answered=unique(answered)))
  stats <- data.frame(model,draws=length(obs),cells=nrow(cells),cells_outside=sum(cells$outside),
    posterior_predictive_tail=mean(sim>=obs),countries=nrow(countries),
    countries_outside=sum(countries$outside),observed_median=median(obs),
    replicated_median=median(sim))
  list(predictive_summary=stats,predictive_cells=cells,predictive_countries=countries,
       predictive_answered=groups)
}

# Average probabilities over draws before scoring each held-out binary outcome.
# Grouped sums are exactly equivalent to averaging over individual participants.
th_score <- function(fits,test) {
  N <- test$N
  Y <- test$Y
  country <- c("Overall",rownames(N))
  pool <- function(x) c(sum(x),rowSums(x))
  n <- pool(N)
  score <- function(fit) {
    stopifnot(fit$spec$split=="train",identical(rownames(fit$spec$dat$N),rownames(N)))
    p <- matrix(rowMeans(th_prob(fit)),nrow(N))
    stopifnot(all(p>0 & p<1))
    brier <- pool(Y*(1-p)^2+(N-Y)*p^2)/n
    logp <- pool(Y*log(p)+(N-Y)*log1p(-p))/n
    # Fixed probability bands [0,.1),...,[.9,1]. Omit empty bins.
    ix <- which(N>0)
    cal <- function(group,kind) {
      totals <- rowsum(cbind(n=N[ix],y=Y[ix],expected=(N*p)[ix]),group)
      data.frame(model=fit$spec$model,group=kind,level=rownames(totals),
        participants=totals[,"n"],observed_n=totals[,"y"],
        observed_pct=100*totals[,"y"]/totals[,"n"],
        predicted_pct=100*totals[,"expected"]/totals[,"n"],row.names=NULL)
    }
    tab <- rbind(cal(rep("Overall",length(ix)),"overall"),cal(col(N)[ix]+3L,"answered"),
                 cal(floor(10*p[ix])*10,"risk_lower_pct"))
    list(brier=brier,logp=logp,cal=tab,prob=c(p))
  }
  a <- score(fits$baseline)
  b <- score(fits$hierarchical)
  scores <- data.frame(country,train_n=pool(fits$baseline$spec$dat$N),participants=n,ratings=n,
    brier_baseline=a$brier,brier_hierarchical=b$brier,logp_baseline=a$logp,
    logp_hierarchical=b$logp,brier_change=b$brier-a$brier,logp_change=b$logp-a$logp)
  probs <- data.frame(country=rep(rownames(N),3),answered=rep(4:6,each=nrow(N)),
                      p_baseline=a$prob,p_hierarchical=b$prob)
  list(holdout_scores=scores,holdout_calibration=rbind(a$cal,b$cal),
       holdout_probabilities=probs)
}

threshold_run <- function(endpoint) {
  stopifnot(length(endpoint)==1L,endpoint %in% c("2A","2B"))
  old <- Sys.umask("0077")
  on.exit(Sys.umask(old))
  need("posterior")
  jobs <- hh_workers()
  dat <- th_input(endpoint)
  folder <- file.path("output","M4G",endpoint)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE,mode="0700")
  models <- c("baseline","hierarchical")
  fits <- function(split) setNames(lapply(models,function(model)
    th_fit(dat[[split]],split,model,folder,jobs)),models)
  full <- fits("full")
  train <- fits("train")
  combine <- function(tabs) {
    out <- lapply(names(tabs[[1]]),function(key)
      do.call(rbind,lapply(tabs,function(x) x[[key]])))
    setNames(out,names(tabs[[1]]))
  }
  diag <- combine(lapply(c(full,train),th_diagnostics))
  if (any(with(diag$diagnostics,parameter_flags+energy_flags)>0))
    warning("Review threshold sampling diagnostics before interpreting results.")
  out <- c(diag,combine(lapply(full,th_predict)),th_score(train,dat$test))
  for (key in names(out)) write.csv(out[[key]],file.path(folder,paste0(key,".csv")),
                                    fileEncoding="UTF-8",row.names=FALSE)
  print(out$diagnostics,row.names=FALSE)
  print(out$predictive_summary,row.names=FALSE)
  print(out$holdout_scores[1,],row.names=FALSE)
  invisible(out)
}
