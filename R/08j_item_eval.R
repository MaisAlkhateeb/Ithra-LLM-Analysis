# Source R/08h_prediction.R first. P is a training fit's posterior predictive
# mass for a new person, indexed by country, pattern and number answered - 3.
iv_predict <- function(d,P,endpoint) {
  x <- as.matrix(d[paste0("R",7:12)])
  g <- match(d$Country,dimnames(P)[[1]])
  rated <- !is.na(x)
  r <- rowSums(rated)
  stopifnot(endpoint %in% c("1A","1B"), !anyNA(d$Country), !anyNA(g), length(d$Valid)==nrow(d),
    !anyDuplicated(dimnames(P)[[1]]), all(x[rated] %in% 1:4), all(r %in% 4:6),
    dim(P)[1]==length(unique(g)),dim(P)[2]==64L,dim(P)[3] %in% c(3L,22L), all(P>=0),
    max(abs(apply(P,c(1,3),sum)-1))<1e-8, all(d$Valid==r))
  y <- if(endpoint=="1B") x==4 else x>=3
  k <- rowSums(y,na.rm=TRUE)
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  # Select the correct country's joint distribution at the actual answer count.
  gr <- r-4L
  if(dim(P)[3]==22L) {
    stopifnot(identical(dimnames(P)[[3]],as.character(which(rowSums(pat)>=4)-1L)))
    gr <- match(drop(rated%*%2^(0:5)),as.integer(dimnames(P)[[3]]))-1L
  }
  Q <- matrix(aperm(P,c(1,3,2)),ncol=64)[g+dim(P)[1]*gr,,drop=FALSE]
  p <- Q %*% pat
  p[!rated] <- NA_real_
  # Sum over all completions of DK before taking logs. Counts and the threshold
  # are functions of the *observed* items only, with the same mask for each draw.
  possible <- tcrossprod(rated & y,1-pat)+tcrossprod(rated & !y,pat)==0
  joint <- rowSums(Q*possible)
  count <- tcrossprod(rated,pat)
  mass <- do.call(cbind,lapply(0:6,function(j) rowSums(Q*(count==j))))
  event <- rowSums(mass[,5:7,drop=FALSE])
  pk <- mass[cbind(seq_along(k),k+1)]
  stopifnot(all(rowSums(possible)==2^(6-r)), max(abs(rowSums(mass)-1))<1e-8,
    all(joint>0 & joint<=pk+1e-12), all(event>0 & event<1))
  list(y=y,p=p,brier=(p-y)^2,logp=log(joint),k=k,mass=mass,count_logp=log(pk),
       event=event,event_brier=(event-(k>=4))^2,event_logp=dbinom(k>=4,1,event,log=TRUE))
}

iv_evaluate <- function(d,P,out,endpoint,version,original_root) {
  stopifnot(dir.exists(out),version %in% c("v2","v3","v4"),nrow(d)==6560L,
            length(d$ID)==nrow(d),!anyNA(d$ID),!anyDuplicated(d$ID))
  z <- iv_predict(d,P,endpoint)
  # Accept the original pipeline layout or the archived aggregate export.
  archive <- dir.exists(file.path(original_root,paste0("M4G-",endpoint),"holdout"))
  comp <- file.path(original_root,if(archive) "Comparison" else "comparison")
  folder <- if(archive) paste0("M4G-",endpoint) else if(endpoint=="1A") "hierarchical" else "1B"
  get <- function(name) csv_in(file.path(original_root,folder,"holdout",paste0(name,".csv")))
  pilot <- get("pilot")
  diag <- get("holdout_diagnostics")
  stopifnot(nrow(pilot)==1L,pilot$chains==4L,pilot$warmup==2000L,pilot$retained==2000L,
    sum(diag$model=="hierarchical")==1L,all(diag$draws==8000L),
    all(diag$energy_flags==0 & diag$parameter_flags==0))
  align <- function(a,keys,want) {
    stopifnot(!anyDuplicated(keys),setequal(keys,want),!anyNA(a))
    a[match(want,keys),,drop=FALSE]
  }
  old <- csv_in(file.path(comp,"by_country.csv"))
  old <- old[old$model==endpoint,]
  countries <- old$country[old$country!="Overall"]
  sets <- c(list(Overall=seq_len(nrow(d))),split(seq_len(nrow(d)),factor(d$Country,levels=countries)))
  old <- align(old,old$country,names(sets))
  ref <- get("holdout_scores")
  ref <- align(ref,ref$country,names(sets))
  ratings <- vapply(sets,function(i) sum(d$Valid[i]),numeric(1))
  stopifnot(length(countries)==50L,setequal(countries,d$Country),
    all(old$unit=="rating"),old$train_n[1]==26227L,
    sum(old$train_n[-1])==old$train_n[1],all(old$participants==lengths(sets)),
    all(round((old$train_n[-1]+lengths(sets)[-1])/5)==lengths(sets)[-1]),
    all(old$ratings==ratings),ratings[1]==38708L)
  for(nm in c("train_n","participants","ratings","brier_hierarchical","logp_hierarchical"))
    stopifnot(max(abs(old[[nm]]-ref[[nm]]))<1e-10)

  avg <- function(x,groups=sets) vapply(groups,function(i) mean(x[i],na.rm=TRUE),numeric(1))
  rating_avg <- function(x) vapply(sets,function(i) mean(x[i,,drop=FALSE],na.rm=TRUE),numeric(1))
  scores <- data.frame(old[c("country","train_n","participants","ratings")],
    observed_pct=100*rating_avg(z$y),predicted_pct=100*rating_avg(z$p),
    brier_original=old$brier_hierarchical,brier=rating_avg(z$brier),
    logp_original=old$logp_hierarchical,logp=avg(z$logp),count_logp=avg(z$count_logp))
  it <- get("holdout_items")
  it <- align(it,it$item,colnames(z$y))
  stopifnot(all(it$ratings==colSums(!is.na(z$y))))
  items <- data.frame(it[c("item","ratings")],observed_pct=100*colMeans(z$y,na.rm=TRUE),
    predicted_pct=100*colMeans(z$p,na.rm=TRUE),brier_original=it$brier_hierarchical,
    brier=colMeans(z$brier,na.rm=TRUE))
  items$delta_brier <- items$brier-items$brier_original

  by_r <- split(seq_len(nrow(d)),d$Valid)
  groups <- c(sets[1],by_r,sets[-1])
  e <- csv_in(file.path(comp,"same_outcome.csv"))
  e <- e[e$source==endpoint & e$outcome==sub("^1","2",endpoint),]
  e <- align(e,e$group,names(groups))
  stopifnot(all(e$level==c("overall",rep("answered",3),rep("country",50))),
    all(e$n==lengths(groups)),all(e$events==round(e$n*avg(z$k>=4,groups))),
    max(abs(e$observed_pct-100*avg(z$k>=4,groups)))<1e-9)
  events <- data.frame(e[c("outcome","level","group","n","events","observed_pct")],
    predicted_original_pct=e$predicted_pct,predicted_pct=100*avg(z$event,groups),
    brier_original=e$brier,brier=avg(z$event_brier,groups),
    logp_original=e$logp,logp=avg(z$event_logp,groups))
  counts <- do.call(rbind,lapply(4:6,function(r) {
    i <- by_r[[as.character(r)]]
    data.frame(answered=r,endorsed=0:r,participants=length(i),
      observed_n=tabulate(z$k[i]+1,r+1),predicted_n=colSums(z$mass[i,1:(r+1),drop=FALSE]))
  }))
  delta <- function(a) transform(a,delta_brier=brier-brier_original,delta_logp=logp-logp_original)
  scores <- delta(scores)
  events <- delta(events)
  change <- function(label,a,w) {
    b <- paired_change(countries,w,old$participants[-1],a$delta_brier[-1],a$delta_logp[-1])
    stopifnot(abs(b$delta_brier-a$delta_brier[1])<1e-10,abs(b$delta_logp-a$delta_logp[1])<1e-10)
    data.frame(target=label,comparison=paste(version,"minus original",endpoint),b)
  }
  paired <- rbind(change("rating_brier_joint_logp",scores,ratings[-1]),
    change("four_or_more",events[events$level!="answered",],old$participants[-1]))
  tabs <- list(holdout_scores=scores,holdout_items=items,holdout_counts=counts,
               holdout_events=events,paired_changes=paired)
  tabs <- lapply(tabs,function(a) data.frame(endpoint=endpoint,version=version,a,row.names=NULL))
  for(nm in names(tabs)) write.csv(tabs[[nm]],file.path(out,paste0(nm,".csv")),
                                    row.names=FALSE,fileEncoding="UTF-8")
  print(tabs$paired_changes,row.names=FALSE)
  invisible(tabs)
}
