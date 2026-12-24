# One internal, unweighted validation split. This tests new people in seen
# countries, not transport to new countries or prediction of missing answers.
source("R/07e_hierarchical.R")

hh_split <- function(d) {
  stopifnot(!anyNA(d$ID),!anyDuplicated(d$ID),!anyNA(d$Country))
  country <- enc2utf8(as.character(d$Country))
  ix <- order(country,d$ID,method="radix")
  group <- match(country[ix],unique(country[ix]))
  set.seed(20270112L,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  test <- unlist(lapply(split(ix,group),function(i) i[sample.int(length(i),round(length(i)/5))]))
  list(train=d[-test,],test=d[test,])
}

hh_baseline <- function(dat,folder,jobs) {
  path <- file.path(folder,"baseline.rds")
  spec <- list(version="baseline-v1",data=dat,seeds=20270200L+1:4,kept=2000L,warmup=2000L)
  if (!file.exists(path)) {
    message("Fitting the country-intercept baseline to training participants")
    init <- hmc_init(dat)
    chains <- parallel::mclapply(spec$seeds,function(seed)
      hmc_chain(init,seed,spec$warmup,spec$kept),mc.cores=jobs,mc.set.seed=FALSE)
    stopifnot(all(vapply(chains,function(ch) is.list(ch) && all(is.finite(ch$draws)),logical(1))))
    tmp <- tempfile(tmpdir=folder)
    saveRDS(list(spec=spec,chains=chains),tmp,compress=FALSE)
    stopifnot(!file.exists(path),file.rename(tmp,path))
  }
  a <- readRDS(path)
  stopifnot(identical(a$spec,spec),length(a$chains)==4L)
  for (k in 1:4) {
    ch <- a$chains[[k]]
    stopifnot(ch$seed==spec$seeds[k],ch$warmup==spec$warmup,nrow(ch$draws)==spec$kept,
              ncol(ch$draws)==nrow(dat$n)+7L,all(is.finite(ch$draws)))
  }
  a$chains
}

hh_holdout <- function() {
  old <- Sys.umask("0077")
  on.exit(Sys.umask(old))
  need(c("posterior","Rcpp"))
  jobs <- as.integer(Sys.getenv("ITHRA_CHAINS","1"))
  cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",if(nzchar(Sys.getenv("SLURM_JOB_ID"))) "1" else "4"))
  if (!jobs %in% 1:4 || !is.finite(cores) || jobs>cores || (.Platform$OS.type=="windows" && jobs>1))
    stop("Choose ITHRA_CHAINS from 1 to 4 within your CPU allocation. Use 1 on Windows.")
  folder <- file.path(hh_folder(),"holdout")
  dir.create(folder,recursive=TRUE,showWarnings=FALSE,mode="0700")
  d <- hh_split(hh_study())
  a <- hmc_cells(d$train)
  b <- hh_data(d$train)
  stopifnot(identical(rownames(a$n),b$countries),all(a$n==b$N),all(a$y==b$Y))
  message(nrow(d$train)," training, ",nrow(d$test)," held out")
  fit <- hh_fit(b,folder,jobs)
  base <- hh_baseline(a,folder,jobs)
  hh_score(d,base,fit,folder)
}

hh_score <- function(d,base,fit,folder) {
  write <- function(x,file) write.csv(x,file.path(folder,paste0("holdout_",file,".csv")),
                                       row.names=FALSE,fileEncoding="UTF-8")
  countries <- levels(factor(d$train$Country))
  G <- length(countries)
  g <- match(d$test$Country,countries)
  stopifnot(!anyNA(g),!any(d$train$ID %in% d$test$ID),all(tabulate(g,G)>0))
  y <- as.matrix(d$test[paste0("R",7:12)])>=3
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  # A missing rating permits both binary values. Sum all compatible joint
  # patterns before taking the logarithm of the average posterior probability.
  ok <- tcrossprod(!is.na(y)&y,1-pat)+tcrossprod(!is.na(y)&!y,pat)==0
  stopifnot(all(rowSums(ok)==2^rowSums(is.na(y))))
  score <- function(chains,model) {
    X <- do.call(rbind,lapply(chains,function(ch) ch$draws))
    metrics <- apply(X,2,function(v) {
      x <- matrix(v,ncol=4)
      c(posterior::rhat(x),posterior::ess_bulk(x),posterior::ess_tail(x))
    })
    err <- unlist(lapply(chains,function(ch)
      ch$diagnostics[ch$warmup+seq_len(nrow(ch$draws)),"delta_H"]))
    flag <- !is.finite(colSums(metrics)) | metrics[1,]>=1.01 |
            metrics[2,]<400 | metrics[3,]<400
    diag <- data.frame(model=model,draws=nrow(X),max_rhat=max(metrics[1,]),
      min_bulk_ess=min(metrics[2,]),min_tail_ess=min(metrics[3,]),parameter_flags=sum(flag),
      energy_flags=sum(!is.finite(err) | abs(err)>100))
    P <- matrix(0,G,64)
    for (i in seq_len(nrow(X))) {
      v <- X[i,]
      if (model=="baseline") {
        eta <- v[6+seq_len(G)]+matrix(rep(v[1]+c(0,v[2:6]),each=G),G)
        P <- P+exp(tcrossprod(eta,pat)-rowSums(log1p(exp(eta))))
      } else {
        P <- P+hh_probs(matrix(v[-(1:9)],G,6),exp(v[9]),pat)
      }
    }
    P <- P/nrow(X)
    stopifnot(max(abs(rowSums(P)-1))<1e-8,all(P>0))
    list(brier=((P%*%pat)[g,]-y)^2,logp=log(rowSums(P[g,]*ok)),diag=diag)
  }
  a <- score(base,"baseline")
  b <- score(fit,"hierarchical")
  diag <- rbind(a$diag,b$diag)
  write(diag,"diagnostics")
  if (any(diag$parameter_flags+diag$energy_flags>0))
    warning("Review holdout sampling diagnostics before interpreting scores.")
  # Lower Brier and higher mean joint log score (nats per person) are better.
  # Overall averages pool observed ratings and participants respectively.
  by_group <- c(list(Overall=seq_along(g)),split(seq_along(g),factor(g,levels=seq_len(G))))
  scores <- do.call(rbind,lapply(by_group,function(i) data.frame(
    participants=length(i),ratings=sum(!is.na(y[i,,drop=FALSE])),
    brier_baseline=mean(a$brier[i,],na.rm=TRUE),brier_hierarchical=mean(b$brier[i,],na.rm=TRUE),
    logp_baseline=mean(a$logp[i]),logp_hierarchical=mean(b$logp[i]),
    total_logp_baseline=sum(a$logp[i]),total_logp_hierarchical=sum(b$logp[i]))))
  scores <- data.frame(country=c("Overall",countries),
    train_n=c(nrow(d$train),tabulate(match(d$train$Country,countries),G)),scores)
  scores$brier_change <- scores$brier_hierarchical-scores$brier_baseline
  scores$logp_change <- scores$logp_hierarchical-scores$logp_baseline
  write(scores,"scores")
  write(data.frame(item=colnames(y),ratings=colSums(!is.na(y)),
    brier_baseline=colMeans(a$brier,na.rm=TRUE),
    brier_hierarchical=colMeans(b$brier,na.rm=TRUE)),"items")
  print(diag,row.names=FALSE)
  print(scores[1,],row.names=FALSE)
  invisible(scores)
}

hh_holdout()
