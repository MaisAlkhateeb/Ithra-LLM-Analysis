# End-to-end reconciliation. Require two newly fitted mids objects with the
# current predictor matrix and exact row order. No earlier cohort may enter.
source("R/common.R")
source("R/03b_core.R")
source("R/05c_invariance.R")
need("mice")
local({
  d <- study(weights=TRUE)
  input <- mi_get(d)
  raw <- as.matrix(input[mi_items])
  read <- function(path) csv_in(file.path("output",path))
  scenarios <- read("M4H/threshold_sensitivity.csv")
  rows <- scenarios[scenarios$Level=="Overall",]
  contrast <- read("M4H/sensitivity.csv")
  methods <- c("polr","pmm")
  check_mi <- function(method) {
    it <- as.integer(Sys.getenv(paste0("ITHRA_MI_ITER_",toupper(method)),Sys.getenv("ITHRA_MI_ITER","20")))
    path <- sprintf("M4C/fy27/%s_m20_iter%d",method,it)
    at <- function(nm) read(file.path(path,paste0(nm,".csv")))
    val <- at("validation")
    obj <- readRDS(file.path("output",path,"imputations_private.rds"))
    fit <- obj$imp
    setup <- at("settings")
    stopifnot(nrow(setup)==1L,setup$seed==fit$seed,setup$method==method,
              setup$seed==if(method=="polr") 20261225L else 20261226L,
              identical(setup$mice,as.character(packageVersion("mice"))),
              identical(setup$R,R.version.string))
    expected <- input
    if (method=="polr") expected[mi_items] <- lapply(expected[mi_items],ordered,levels=1:4)
    stopifnot(nrow(val)==1L, val$method==method, val$eligible_n==32787L,
              val$complete_n==30075L,val$partial_n==2712L,val$observed_cells==193488L,
              val$imputed_cells==3234L,val$countries==50L,val$observed_unchanged,
              val$events==NROW(fit$loggedEvents),val$imputations==20L,val$iterations==it,
              identical(obj$ids,d$ID),inherits(fit,"mids"),identical(fit$data,expected),
              identical(unname(fit$where),unname(is.na(expected))),
              all(fit$method[mi_items]==method),fit$m==20L,fit$iteration==it,it>=20L)
    if (method=="polr") stopifnot(val$ordinal_fallbacks==0L,
        !any(grepl("fallback|multinom",unlist(fit$loggedEvents),ignore.case=TRUE)))
    pooled <- at("pooled")
    stopifnot(identical(pooled$measure,contrast$measure), all(pooled$completed_n==nrow(d)),
              max(abs(pooled$pooled-contrast[[paste0(method,"_pooled")]])) < 1e-8)
    # Reconstruct both binary outcomes from each completion. Compare each
    # country against the saved equal-country inputs and the M4H contrasts.
    ref <- paired_country(d)
    values <- grep("_(pct|pp)$",names(ref),value=TRUE)
    total <- as.matrix(ref[values])*0
    scores <- matrix(0,fit$m,7L)
    for (i in seq_len(fit$m)) {
      z <- mice::complete(fit,i)
      x <- vapply(z[mi_items],function(a) as.integer(as.character(a)),integer(nrow(d)))
      stopifnot(all(x %in% 1:4),all(x[!is.na(raw)]==raw[!is.na(raw)]))
      scores[i,] <- c(100*colMeans(x>=3),mean(x))
      total <- total+as.matrix(paired_country(d,x)[values])/fit$m
    }
    saved <- at("paired_pooled")
    compare <- scenarios[scenarios$Level=="Country" &
                         scenarios$Scenario==paste("Mean across imputations",method),]
    lev <- rows[rows$Scenario==paste("Mean across imputations",method),]
    stopifnot(identical(saved$Country,ref$Country),all(saved$N==ref$N),
              identical(compare$Country,ref$Country),nrow(lev)==1L,lev$N==nrow(d),
              max(abs(total-as.matrix(saved[values])))<1e-8,
              max(abs(total-as.matrix(compare[values])))<1e-8,
              max(abs(colMeans(total)-unlist(lev[values])))<1e-8,
              identical(pooled$measure,c(mi_items,"Score")),
              max(abs(colMeans(scores)-pooled$pooled))<1e-8)
    val
  }
  verified <- do.call(rbind,lapply(methods,check_mi))
  folder <- inv_path("pairwise")
  fitted <- read(paste0(folder,"measurement_invariance.csv"))
  pairs <- read(paste0(folder,"pair_denominators.csv"))
  loc <- read(paste0(folder,"invariance_residuals.csv"))
  targets <- inv_input("pairwise")
  stopifnot(identical(fitted$Model,names(inv_equal)), all(fitted$Sample=="pairwise"),
            all(fitted$N==32787L),all(fitted$Groups==50L),
            all(fitted$Converged & fitted$Admissible),all(fitted$df.scaled==c(450,744,989)),
            nrow(pairs)==750L, nrow(loc)==2250L, all(is.finite(loc$Residual)),
            !anyDuplicated(loc[c("Model","Country","Pair")]),
            isTRUE(all.equal(pairs,inv_counts(targets$z)$pairs,check.attributes=FALSE)))
  for (i in seq_along(inv_names)) {
    chk <- readRDS(cache(paste0("invariance_pairwise_",inv_names[i])))
    stopifnot(identical(chk$input,targets),identical(chk$stage,inv_names[i]),
              isTRUE(all.equal(chk$result$summary,fitted[i,names(chk$result$summary)],check.attributes=FALSE)),
              isTRUE(all.equal(chk$result$residuals,loc[loc$Model==fitted$Model[i],],check.attributes=FALSE)))
  }
  write_out(verified,"refit/imputations.csv")
  write_out(rows,"refit/thresholds.csv")
  write_out(fitted,"refit/invariance.csv")
  print(verified,row.names=FALSE)
  print(fitted,row.names=FALSE)
  message("PASS. Reconciled 40 completions and three ordinal fits on the same 32,787 people.")
  message("Inspect MI traces and logged events, changes in scaled fit and local residuals.")
})
