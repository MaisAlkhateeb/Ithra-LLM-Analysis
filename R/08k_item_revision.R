source("R/07j_item_models.R")
source("R/07k_slopes.R")
source("R/08i_item_ppc.R")
source("R/08j_item_eval.R")

iv_save <- function(x,out,name) {
  write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,fileEncoding="UTF-8")
}
iv_root <- function() file.path("output","M4G","extensions")

iv_diag <- function(fits,dat,split,out) {
  X <- do.call(rbind,lapply(fits,function(f) f$draws))
  stopifnot(length(fits)==4L,nrow(X)==8000L,all(is.finite(X)))
  scales <- exp(X[,if(dat$version=="v4") 7:8 else 7:9])
  colnames(scales) <- c("sd_country","sd_item_country","sd_person")[seq_len(ncol(scales))]
  pars <- cbind(X,scales)
  if (dat$version=="v3") {
    slopes <- exp(X[,grep("^contrast",colnames(X))]%*%t(iv_C))
    colnames(slopes) <- paste0("loading_",items)
    pars <- cbind(pars,slopes)
  }
  m <- t(apply(pars,2,function(v) {
    w <- matrix(v,ncol=4)
    c(mean=mean(v),sd=sd(v),low=unname(quantile(v,.025)),high=unname(quantile(v,.975)),
      rhat=posterior::rhat(w),ess_bulk=posterior::ess_bulk(w),ess_tail=posterior::ess_tail(w))
  }))
  a <- data.frame(parameter=rownames(m),m,row.names=NULL)
  a$review <- with(a,!is.finite(rhat+ess_bulk+ess_tail) | rhat>=1.01 | ess_bulk<400 | ess_tail<400)
  cd <- do.call(rbind,lapply(1:4,function(i) {
    f <- fits[[i]]
    z <- f$diagnostics[f$warmup+seq_len(nrow(f$draws)),,drop=FALSE]
    e <- z[,"delta_H"]
    data.frame(chain=i,seed=f$seed,kept=nrow(z),acceptance=mean(z[,"accepted"]),
      energy_flags=sum(!is.finite(e) | abs(e)>100),max_abs_energy=max(abs(e)))
  }))
  ans <- data.frame(endpoint=dat$endpoint,version=dat$version,split,draws=nrow(X),
    max_rhat=max(a$rhat),min_bulk_ess=min(a$ess_bulk),min_tail_ess=min(a$ess_tail),
    parameter_flags=sum(a$review),energy_flags=sum(cd$energy_flags))
  iv_save(a,out,"parameter_diagnostics")
  iv_save(cd,out,"chain_diagnostics")
  iv_save(ans,out,"diagnostics")
  print(ans,row.names=FALSE)
  if (ans$parameter_flags+ans$energy_flags>0)
    stop("Review sampler flags in ",out," before reporting any estimates.")
  X
}

iv_distribution <- function(dat,X) {
  g <- dat$G
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  function(b) {
    q <- X[b,]
    eta <- matrix(q[9+seq_len(6*g)],g,6)
    h <- rbind(eta+q[10+6*g],eta+q[11+6*g],eta)
    s <- exp(q[9])
    if (dat$version=="v2") P <- hh_probs(h,s,pat) else {
      a <- exp(drop(iv_C%*%tail(q,5)))
      P <- iv3_probs(h,s,a,pat)
    }
    z <- aperm(array(P,c(g,3L,64L)),c(1,3,2))
    dimnames(z) <- list(dat$countries,NULL,as.character(4:6))
    z
  }
}

iv_run <- function(endpoint,version,original_root=file.path("output","M4G")) {
  need(c("posterior","Rcpp"))
  workers <- hh_workers()
  d <- hh_study()
  s <- hh_split(d)
  stopifnot(nrow(s$train)==26227L,nrow(s$test)==6560L,
    !any(s$train$ID %in% s$test$ID),sum(s$test$Valid)==38708L)
  folder <- if(endpoint=="1A") "hierarchical" else "1B"
  archive <- dir.exists(file.path(original_root,paste0("M4G-",endpoint),"holdout"))
  base <- if(archive) "Comparison" else "comparison"
  if(archive) folder <- paste0("M4G-",endpoint)
  need_files <- c(file.path(original_root,base,c("by_country.csv","same_outcome.csv","predictive_checks.csv")),
    file.path(original_root,folder,"holdout",c("pilot.csv","holdout_diagnostics.csv",
                                               "holdout_scores.csv","holdout_items.csv")))
  absent <- need_files[!file.exists(need_files)]
  if(length(absent)) stop("Missing original bayes-four outputs. Restore ",paste(absent,collapse=", "))
  joint <- version=="v4"
  if(joint) iv4_compile() else if(version=="v2") hh_compile() else iv3_compile()
  out <- file.path(iv_root(),endpoint,version)
  for(split in c("full","train")) {
    pop <- if(split=="full") d else s$train
    dat <- if(joint) iv4_data(pop,endpoint) else iv_data(pop,endpoint,version)
    folder <- file.path(out,split)
    fits <- iv_fit(dat,split,folder,workers)
    X <- iv_diag(fits,dat,split,folder)
    draw <- if(joint) iv4_distribution(dat,X) else iv_distribution(dat,X)
    if(split=="full") {
      message("Replicating country cells, endorsement counts and item pairs.")
      pc <- if(joint) iv4_ppc(d,draw,nrow(X),folder,endpoint) else
        iv_ppc(d,draw,nrow(X),folder,endpoint,version)
      print(pc,row.names=FALSE)
      tails <- c(pc$posterior_predictive_tail,pc$count_predictive_tail)
      if(any(tails<.025 | tails>.975)) warning("Extreme predictive discrepancy for ",endpoint,
        " ",version,". Inspect the count and cell checks.")
    } else {
      message("Scoring new respondents in the original countries.")
      P <- draw(1L)
      for(i in 2:nrow(X)) P <- P+draw(i)
      iv_evaluate(s$test,P/nrow(X),out,endpoint,version,original_root)
    }
  }
  invisible(NULL)
}
