# Report changes only for like outcomes on the original participant split.
source("R/08k_item_revision.R")

iv_compare <- function(original_root=file.path("output","M4G")) {
  comp <- if (dir.exists(file.path(original_root,"comparison"))) "comparison" else "Comparison"
  old <- csv_in(file.path(original_root,comp,"predictive_checks.csv"))
  tables <- list()
  for (id in c("1A","1B")) {
    cell <- subset(old,outcome==id & check=="country_item")
    cnt <- subset(old,outcome==id & check=="endorsement_count")
    stopifnot(nrow(cell)==1L,nrow(cnt)==1L,cell$cells==300L,cnt$cells==18L)
    for (v in c("v2","v3","v4")) {
      read <- function(name) {
        x <- csv_in(file.path(iv_root(),id,v,paste0(name,".csv")))
        if("endpoint" %in% names(x)) stopifnot(all(x$endpoint==id),all(x$version==v))
        x
      }
      diag <- rbind(read("full/diagnostics"),read("train/diagnostics"))
      stopifnot(nrow(diag)==2L,all(diag$split==c("full","train")),all(diag$draws==8000),
                all(diag$parameter_flags==0 & diag$energy_flags==0))
      p <- read("full/predictive_summary")
      pairs <- read("full/predictive_pairs")
      s <- read("holdout_scores")
      e <- read("holdout_events")
      changes <- read("paired_changes")
      stopifnot(nrow(p)==1L,p$cells==300,p$count_bins==18,p$draws==8000,
        nrow(pairs)==15,sum(pairs$outside)==p$pairs_outside,nrow(s)==51L,
        s$country[1]=="Overall",s$participants[1]==6560,s$ratings[1]==38708,
        nrow(e)==54L,e$level[1]=="overall",e$n[1]==s$participants[1],nrow(changes)==2L)
      performance <- function(label,b,l,count_l,eb,el,ncell,tcell,ncnt,tcnt,npair) {
        data.frame(endpoint=id,version=label,rating_brier=b,pattern_logp=l,count_logp=count_l,
          event_brier=eb,event_logp=el,cells_outside_300=ncell,cell_tail=tcell,
          counts_outside_18=ncnt,count_tail=tcnt,pairs_outside_15=npair,
          extreme_tail=any(c(tcell,tcnt)<.025 | c(tcell,tcnt)>.975))
      }
      perf <- performance(v,s$brier[1],s$logp[1],s$count_logp[1],e$brier[1],e$logp[1],
         p$cells_outside,p$posterior_predictive_tail,p$count_bins_outside,
         p$count_predictive_tail,p$pairs_outside)
      if (v=="v2") {
        perf <- rbind(performance("original",s$brier_original[1],s$logp_original[1],NA_real_,
          e$brier_original[1],e$logp_original[1],cell$outside,cell$tail,
          cnt$outside,cnt$tail,NA_integer_),perf)
      } else {
        same <- function(a,b,fields) stopifnot(identical(a[fields],b[fields]))
        same(s,s2,c("country","participants","ratings","observed_pct","brier_original","logp_original"))
        same(e,e2,c("group","level","n","events","brier_original","logp_original"))
        diff_row <- function(target,x,y,keep,w,n) {
          b <- paired_change(s$country[-1],w[keep],n[keep],(x$brier-y$brier)[keep],(x$logp-y$logp)[keep])
          stopifnot(abs(b$delta_brier-(x$brier[1]-y$brier[1]))<1e-10,
                    abs(b$delta_logp-(x$logp[1]-y$logp[1]))<1e-10)
          data.frame(endpoint=id,version=v,target=target,comparison=paste(v,"minus",y$version[1],id),b)
        }
        stopifnot(identical(e$group[e$level=="country"],s$country[-1]))
        changes <- rbind(changes,
          diff_row("rating_brier_joint_logp",s,s2,s$country!="Overall",s$ratings,s$participants),
          diff_row("four_or_more",e,e2,e$level=="country",e$n,e$n))
      }
      # Adjacent revisions, always compared on exactly the same split.
      s2 <- s
      e2 <- e
      counts <- read("holdout_counts")
      stopifnot(nrow(counts)==18L,sum(counts$observed_n)==6560L,
                abs(sum(counts$predicted_n)-6560)<1e-5)
      counts$gap_pp <- 100*(counts$predicted_n-counts$observed_n)/counts$participants
      perf$count_tv_pct <- ifelse(perf$version=="original",NA_real_,
        50*sum(abs(counts$predicted_n-counts$observed_n))/sum(counts$observed_n))
      pairs$gap_pp <- 100*(pairs$fitted_n-pairs$observed_n)/pairs$valid_n
      tables[[paste(id,v)]] <- list(performance=perf,paired_changes=changes,
        diagnostics=diag,calibration=e[e$level!="country",],items=read("holdout_items"),
        pairs=data.frame(endpoint=id,version=v,pairs),counts=counts)
    }
  }
  out <- file.path(iv_root(),"comparison")
  dir.create(out,recursive=TRUE,showWarnings=FALSE,mode="0700")
  all_tables <- lapply(names(tables[[1]]),function(name) {
    x <- do.call(rbind,lapply(tables,"[[",name))
    rownames(x) <- NULL
    iv_save(x,out,name)
    x
  })
  print(all_tables[[1]],digits=6,row.names=FALSE)
  if(any(subset(all_tables[[1]],version!="original")$extreme_tail))
    warning("At least one revision still has an extreme predictive discrepancy. Inspect counts and pairs.")
  invisible(setNames(all_tables,names(tables[[1]])))
}
