# M4G. Compare like outcomes on a shared participant holdout.
# Predictions condition on the country and which ratings were supplied.
source("R/07h_strong.R")
source("R/07i_threshold.R")

# Marginalise the participant effect and then average over posterior draws.
# For a mask, sum the probabilities of all response vectors reaching four
# observed endorsements. Never multiply the six marginal probabilities.
event_probability <- function(P,pat,country_index,rated) {
  cutoff <- tcrossprod(pat) >= 4
  stopifnot(all(rowSums(rated)>=4),ncol(rated)==6, ncol(P)==64,
            all(P>=0),max(abs(rowSums(P)-1))<1e-7)
  m <- 1L+drop(rated %*% 2^(0:5))
  (P %*% cutoff)[cbind(country_index,m)]
}

# Country-block bootstrap of the paired change for these fitted predictions.
# Do not refit in a bootstrap replicate. This describes split-specific
# heterogeneity across countries, not uncertainty from retraining or new sites.
paired_change <- function(country,loss_n,log_n,db,dl) {
  n <- length(country)
  stopifnot(n==50, !anyDuplicated(country),all(loss_n>0),all(log_n>0))
  set.seed(20271225L)
  k <- matrix(sample.int(n,n*5000L,replace=TRUE),n)
  interval <- function(w,x) {
    boot <- colSums(matrix((w*x)[k],n))/colSums(matrix(w[k],n))
    unname(quantile(boot,c(.025,.975)))
  }
  b <- interval(loss_n,db)
  l <- interval(log_n,dl)
  data.frame(delta_brier=weighted.mean(db,loss_n),brier_lo=b[1],brier_hi=b[2],
    delta_logp=weighted.mean(dl,log_n),logp_lo=l[1],logp_hi=l[2],
    countries_lower_brier=sum(db<0),countries_higher_logp=sum(dl>0))
}

compare_four <- function() {
  d <- hh_study()
  split <- hh_split(d)
  test <- split$test
  stopifnot(!any(test$ID %in% split$train$ID),nrow(test)==6560L,nrow(split$train)==26227L)
  root <- file.path("output","M4G")
  paths <- c("1A"="hierarchical","1B"="1B","2A"="2A","2B"="2B")
  get <- function(k,file) {
    path <- file.path(root,paths[[k]],paste0(file,".csv"))
    if(!file.exists(path)) stop("Missing ",path,". Run bayes-",tolower(k)," first.")
    csv_in(path)
  }
  save <- function(x,name) write_out(x,paste0("M4G/comparison/",name,".csv"))
  scores <- diags <- checks <- change <- common <- list()
  countries <- levels(factor(test$Country))
  for(k in names(paths)) {
    item <- startsWith(k,"1")
    prefix <- if(item) "holdout/" else ""
    a <- get(k,paste0(prefix,"holdout_scores"))
    i <- a$country!="Overall"
    a <- a[c(which(!i),match(countries,a$country)),]
    stopifnot(nrow(a)==51L, !anyNA(a),a$country[1]=="Overall",
              a$participants[1]==nrow(test),a$train_n[1]==nrow(split$train),
              all(a$participants[-1]==tabulate(match(test$Country,countries))),
              all(a$train_n[-1]==tabulate(match(split$train$Country,countries))),
              all(a$ratings[-1]==if(item) rowsum(test$Valid,factor(test$Country,levels=countries))[,1] else a$participants[-1]))
    b <- a[-1,]
    delta <- paired_change(b$country,b$ratings,b$participants,b$brier_change,b$logp_change)
    stopifnot(abs(delta$delta_brier-a$brier_change[1])<1e-10,
              abs(delta$delta_logp-a$logp_change[1])<1e-10)
    change[[k]] <- data.frame(model=k,comparison="Revised minus baseline",delta)
    scores[[k]] <- data.frame(model=k,unit=if(item) "rating" else "person",
      a[c("country","train_n","participants","ratings","brier_baseline","brier_hierarchical",
          "logp_baseline","logp_hierarchical","brier_change","logp_change")])
    pc <- get(k,"predictive_summary")
    if(item) {
      diag <- get(k,"holdout/holdout_diagnostics")
      par <- get(k,"parameter_diagnostics")
      ch <- get(k,"chain_diagnostics")
      stopifnot(nrow(par)==312L,nrow(ch)==4L,nrow(diag)==2L)
      diags[[k]] <- data.frame(outcome=k,rbind(
        data.frame(split="full",model="hierarchical",draws=sum(ch$kept),max_rhat=max(par$rhat),
          min_bulk_ess=min(par$ess_bulk),min_tail_ess=min(par$ess_tail),parameter_flags=sum(par$review),
          energy_flags=sum(ch$n_nonfinite+ch$n_abs_energy_over_100)),data.frame(split="train",diag)))
      checks[[k]] <- data.frame(outcome=k,check=c("country_item","endorsement_count"),
        cells=c(pc$cells,pc$count_bins),outside=c(pc$cells_outside,pc$count_bins_outside),
        tail=c(pc$posterior_predictive_tail,pc$count_predictive_tail))
    } else {
      diag <- get(k,"diagnostics")
      stopifnot(nrow(diag)==4L)
      diags[[k]] <- data.frame(outcome=k,diag[setdiff(names(diag),"gradient_error")])
      p <- pc[pc$model=="hierarchical",]
      checks[[k]] <- data.frame(outcome=k,check="country_answered",cells=p$cells,
                                outside=p$cells_outside,tail=p$posterior_predictive_tail)
    }
  }
  combine <- function(x) do.call(rbind,unname(x))
  diag <- combine(diags)
  save(diag,"diagnostics")
  if(any(diag$parameter_flags+diag$energy_flags>0) || anyNA(diag) || any(diag$draws!=8000L))
    stop("Review chain flags or draw counts before comparing results.")
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  for (letter in c("A","B")) {
    key <- paste0("1",letter)
    direct <- paste0("2",letter)
    strong <- letter=="B"
    train <- if(strong) strong_items(split$train) else split$train
    dat <- hh_data(train)
    fit <- hh_fit(dat,file.path(root,paths[key],"holdout"),read_only=TRUE,strong=strong)
    X <- do.call(rbind,lapply(fit,function(z) z$draws))
    P <- matrix(0,length(countries),64)
    message("Scoring held-out four-of-six events implied by ",key)
    for (b in seq_len(nrow(X))) {
      v <- X[b,]
      P <- P+hh_probs(matrix(v[-(1:9)],ncol=6),exp(v[9]),pat)
    }
    P <- P/nrow(X)
    country <- match(test$Country,dat$countries)
    x <- as.matrix(test[items])
    y <- if(strong) x==4 else x>=3
    event <- rowSums(y,na.rm=TRUE)>=4
    pp <- event_probability(P,pat,country,!is.na(x))
    q <- get(direct,"holdout_probabilities")
    idx <- match(paste(test$Country,test$Valid),paste(q$country,q$answered))
    stopifnot(!anyNA(idx), nrow(q)==150, !anyDuplicated(paste(q$country,q$answered)))
    probs <- cbind(implicit=pp,direct=q$p_hierarchical[idx],baseline=q$p_baseline[idx])
    stopifnot(all(probs>0 & probs<1))
    brier <- (probs-event)^2
    logp <- log(ifelse(matrix(event,nrow(probs),3),probs,1-probs))
    bycountry <- split(seq_len(nrow(test)),factor(test$Country,levels=countries))
    sets <- c(list(Overall=seq_len(nrow(test))),split(seq_len(nrow(test)),test$Valid),bycountry)
    t <- combine(lapply(seq_along(sets),function(j) {
      ix <- sets[[j]]
      data.frame(outcome=direct,level=if(j==1) "overall" else if(j<=4) "answered" else "country",
        group=names(sets)[j],source=c(key,direct,"country_only"),n=length(ix),
        events=sum(event[ix]),observed_pct=100*mean(event[ix]),
        predicted_pct=100*colMeans(probs[ix,,drop=FALSE]),
        brier=colMeans(brier[ix,,drop=FALSE]),logp=colMeans(logp[ix,,drop=FALSE]),row.names=NULL)
    }))
    # Independent cross-checks of all reported Brier and mean log scores.
    st <- scores[[direct]]
    for (j in 2:3) {
      check <- t[t$source==c(key,direct,"country_only")[j] & t$level!="answered",]
      variant <- if(j==2) "hierarchical" else "baseline"
      stopifnot(identical(check$group,st$country),
          max(abs(check$brier-st[[paste0("brier_",variant)]]))<1e-9,
          max(abs(check$logp-st[[paste0("logp_",variant)]]))<1e-9)
    }
    possible <- tcrossprod(!is.na(y)&y,1-pat)+tcrossprod(!is.na(y)&!y,pat)==0
    stopifnot(abs(mean(((P%*%pat)[country,]-y)^2,na.rm=TRUE)-scores[[key]]$brier_hierarchical[1])<1e-9,
      abs(mean(log(rowSums(P[country,]*possible)))-scores[[key]]$logp_hierarchical[1])<1e-9)
    country_change <- function(a) vapply(bycountry,function(i) mean(a[i,2]-a[i,1]),numeric(1))
    change[[paste0("direct_",letter)]] <- data.frame(model=direct,
      comparison=paste(direct,"minus",key,"on identical four-of-six events"),
      paired_change(countries,lengths(bycountry),lengths(bycountry),country_change(brier),country_change(logp)))
    common[[direct]] <- t
  }
  a <- combine(scores)
  save(a,"by_country")
  save(a[a$country=="Overall",],"overall")
  save(combine(change),"paired_changes")
  save(combine(checks),"predictive_checks")
  save(combine(common),"same_outcome")
  print(a[a$country=="Overall",],row.names=FALSE)
  print(subset(combine(common),level=="overall"),row.names=FALSE)
  print(combine(checks),row.names=FALSE)
  invisible(a)
}
