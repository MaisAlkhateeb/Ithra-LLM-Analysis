# M4C functions. The two entry points run independently. No scores are imputed.
source("R/03c_aux.R")
source("R/04p_paired.R")
source("R/04p_items.R")
mi_items <- paste0("R", 7:12)
mi_get <- function(d) {
  x <- as.matrix(d[mi_items])
  mask <- is.na(x)
  # The observed-data audit in M4A-C establishes that the only missing
  # responses in this eligible set are explicit "Don't know" selections.
  stopifnot(nrow(d) == 32787L, !anyNA(d$ID), !anyDuplicated(d$ID),
            all(x[!mask] %in% 1:4), sum(mask) == 3234L,
            sum(rowSums(mask) > 0L) == 2712L, all(rowSums(mask) <= 2L),
            all(d$Age >= 18 & d$Age <= 84), length(unique(d$Country)) == 50L,
            "Valid" %in% names(d), all(d$Valid == rowSums(!mask)))
  stopifnot(all(c("DK","Blank","Eligible","Yes","AgeOK") %in% names(d)),
            all(d$DK == rowSums(mask)), all(d$Blank == 0), all(d$Eligible & d$Yes & d$AgeOK))
  z <- d[mi_items]
  z$Age <- d$Age
  for (s in c("Gender", "Education", "Country")) {
    if (anyNA(d[[s]]) || any(!nzchar(trimws(as.character(d[[s]])))))
      stop("Incomplete predictor ", s, ". Preserve refusal categories and inspect the source.")
    z[[s]] <- factor(d[[s]])
  }
  a <- dk_aux(d)$data
  z$Children <- a$Children
  z$Familiarity <- factor(a$Familiarity)
  z$Chat <- factor(a$Chat)
  z$AI_view <- factor(a$AI_view)
  z$UCLA <- a$UCLA
  z$Mood <- a$Mood
  # Keep code 11 (DK) as its own predictor category, never a higher value
  # of social connection. DK on the six target items is imputed separately.
  z$Connection <- factor(a$Connection)
  z$LogOtherDK <- log1p(a$Elsewhere)
  stopifnot(!anyNA(z[setdiff(names(z),mi_items)]))
  z
}
mi_cluster_mean <- function(y, country) {
  ok <- !is.na(y)
  y <- as.numeric(y[ok])
  cc <- droplevels(factor(country[ok]))
  g <- nlevels(cc)
  stopifnot(g >= 2, length(y) > 1, !anyNA(cc))
  est <- mean(y)
  ss <- rowsum(matrix(y - est, ncol=1L), cc, reorder=FALSE)
  # Country-clustered CR1 variance for an intercept-only model of y.
  c(n=length(y), clusters=g, estimate=est,
    variance=(g/(g-1)) * sum(ss^2) / length(y)^2)
}
mi_estimates <- function(x, country) {
  # Observed item percentages use item-specific substantive answers.
  # Each observed score averages the four to six recorded ratings.
  stopifnot(all(rowSums(!is.na(x))>=4L))
  dat <- cbind(100 * (x >= 3L), Score=rowMeans(x, na.rm=TRUE))
  m <- t(apply(dat, 2, mi_cluster_mean, country=country))
  data.frame(measure=colnames(dat), unit=c(rep("percent", 6), "points"),
             m, row.names=NULL)
}
mi_distribution <- function(x, country, fill, is_imputed) {
  # Compare observed and filled cells separately, keeping zero-count levels.
  out <- lapply(seq_len(ncol(x)), function(j) {
    idx <- (fill[,j] == is_imputed)
    tab <- table(country=factor(country)[idx], rating=factor(x[idx,j], levels=1:4))
    data.frame(item=colnames(x)[j], as.data.frame(tab, stringsAsFactors=FALSE),
        denominator=rep(rowSums(tab), 4L), row.names=NULL)
  })
  ret <- do.call(rbind, out)
  ret$pct <- ifelse(ret$denominator > 0, 100 * ret$Freq / ret$denominator, NA_real_)
  ret
}
# A checkpoint contains private data. Use an atomic rename on the same
# filesystem so an interrupted write cannot destroy the last good iteration.
mi_save_private <- function(object, path) {
  tmp <- tempfile("mi-", tmpdir=dirname(path))
  on.exit(unlink(tmp), add=TRUE)
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) stop("Cannot save private file ", path)
}

mi_validate_fit <- function(imp, options, target, on_events) {
  ev <- imp$loggedEvents
  if (!is.null(ev)) {
    on_events(ev)
    if (target == "polr" && any(grepl("fallback|multinom", unlist(ev), ignore.case=TRUE)))
      stop("mice logged a fallback from ordinal regression. Inspect events before pooling.")
  }
  if (!identical(imp$method, options$method))
    stop("An item changed method. Review the event log.")
  stopifnot(inherits(imp,"mids"), imp$m == options$m, imp$seed == options$seed,
            identical(imp$data, options$data), identical(unname(imp$where),unname(options$where)),
            length(imp$lastSeedValue) > 0L, is.finite(imp$iteration),
            imp$iteration >= 1, imp$iteration <= options$maxit)
}

# mice 3.17 uses qr$coef for qr$coefficients in estimice(). With the project's
# partial-match diagnostics enabled this can crowd out substantive warnings.
mi_sample <- function(sampler, args) {
  withCallingHandlers(do.call(sampler,args), warning=function(w) {
    if (identical(conditionCall(w),quote(qr$coef)) &&
        identical(conditionMessage(w),"partial match of 'coef' to 'coefficients'"))
      invokeRestart("muffleWarning")
  })
}

# Advance one complete sweep through all chains at a time. mice.mids restores
# the saved RNG state. Pass the method-specific arguments on every continuation.
mi_fit <- function(options, method, ids, checkpoint, on_events) {
  extras <- if (method == "pmm") list(donors=5L, matchtype=1L) else
    list(polr.to.loggedEvents=TRUE, nnet.MaxNWts=5000L)
  versions <- vapply(c("mice","MASS","nnet"), function(p)
    as.character(utils::packageVersion(p)), character(1))
  key <- list(ids=ids, settings=options[setdiff(names(options), c("data","where","printFlag"))],
              extras=extras, R=R.version.string, packages=versions, RNG=RNGkind(),
              contrasts=getOption("contrasts"))
  imp <- NULL
  if (file.exists(checkpoint)) {
    saved <- readRDS(checkpoint)
    if (!identical(key, saved$key) || !identical(saved$imp$data,options$data))
      stop("Checkpoint data or settings differ. Preserve this run and use a fresh worktree.")
    imp <- saved$imp
    rm(saved)
    mi_validate_fit(imp, options, method, on_events)
    message("Resuming ", method, " after iteration ", imp$iteration, " of ", options$maxit)
  }
  while (is.null(imp) || imp$iteration < options$maxit) {
    completed <- if (is.null(imp)) 0L else imp$iteration
    if (is.null(imp)) {
      start <- options
      start$maxit <- 1L
      imp <- mi_sample(mice::mice, c(start,extras))
    } else {
      imp <- mi_sample(mice::mice.mids, c(list(obj=imp, maxit=1L,
                                               printFlag=options$printFlag),extras))
    }
    # Avoid nesting the entire previous mids object in every recorded call.
    imp$call <- match.call()
    stopifnot(imp$iteration == completed + 1L)
    mi_validate_fit(imp, options, method, on_events)
    mi_save_private(list(key=key,imp=imp), checkpoint)
    message("Saved ",method," iteration ",imp$iteration," of ",options$maxit)
  }
  imp
}

mi_run <- function(method) {
  stopifnot(method %in% c("polr", "pmm"))
  need("mice")
  if (utils::packageVersion("mice") < "3.15.0")
    stop("Use mice 3.15.0 or later and record the installed version.")
  d <- study(weights=TRUE)
  input <- mi_get(d)
  raw <- as.matrix(input[mi_items])
  fill <- is.na(raw)
  if (method == "polr") input[mi_items] <- lapply(input[mi_items], ordered, levels=1:4)
  meth <- setNames(rep("", ncol(input)), names(input))
  meth[mi_items] <- method
  pm <- matrix(0L, ncol(input), ncol(input), dimnames=list(names(input), names(input)))
  pm[mi_items,] <- 1L
  diag(pm) <- 0L
  iters <- as.integer(Sys.getenv(paste0("ITHRA_MI_ITER_",toupper(method)),
                                  Sys.getenv("ITHRA_MI_ITER","20")))
  stopifnot(is.finite(iters), iters >= 20L)
  tag <- paste0("M4C/fy27/", method, "_m20_iter", iters, "/")
  save_table <- function(z, fn) write_out(z, paste0(tag, fn, ".csv"))
  if (file.exists(outpath(paste0(tag, "pooled.csv"))))
    stop("This analysis already exists. Archive the folder or choose more iterations before rerunning.")
  seed <- if (method=="polr") 20261225L else 20261226L
  save_table(data.frame(method, m=20, iters, seed, R=R.version.string,
                        mice=as.character(utils::packageVersion("mice")),
                        eligible_n=nrow(d), countries=length(unique(d$Country)),
                        imputed_cells=sum(fill), checkpoint_every=1L), "settings")
  save_table(data.frame(outcome=rownames(pm), pm, row.names=NULL), "predictors_planned")
  # No ID, survey weights, LLM scores or derived endorsements enter any imputation model.
  # PMM uses numeric responses; polr uses ordered factors. Keep the trials separate.
  opts <- list(data=input, method=meth, predictorMatrix=pm, where=is.na(input),
               m=20L, maxit=iters, seed=seed, printFlag=TRUE)
  checkpoint <- cache(paste0("mi_",method,"_m20_iter",iters))
  imp <- mi_fit(opts, method, d$ID, checkpoint, function(ev) save_table(ev,"events"))
  stopifnot(imp$iteration == iters, all(is.finite(imp$chainMean[mi_items,,,drop=FALSE])),
            all(is.finite(imp$chainVar[mi_items,,,drop=FALSE])))
  mi_save_private(list(ids=d$ID, imp=imp), outpath(paste0(tag, "imputations_private.rds")))
  save_table(data.frame(outcome=rownames(imp$predictorMatrix),
                        imp$predictorMatrix, row.names=NULL), "predictors_used")
  ev <- imp$loggedEvents
  if (is.null(ev)) ev <- data.frame(note="No events logged by mice")
  save_table(ev, "events")
  if (!is.null(imp$loggedEvents)) warning("Review all imputation events, including any predictor exclusions.")
  pdf(outpath(paste0(tag, "traces.pdf")), width=11, height=8)
  tryCatch({
    par(mfrow=c(3,2), mar=c(3.5,4,3,1))
    for (item in mi_items) {
      for (quantity in c("chainMean", "chainVar")) {
        matplot(imp[[quantity]][item,,], type="l", lty=1, col=grDevices::hcl.colors(imp$m, "Dark 3"),
                main=paste(item, quantity), xlab="Iteration", ylab="Imputed ratings")
      }
    }
  }, finally=dev.off())
  save_table(as.data.frame.table(imp$chainMean[mi_items,,,drop=FALSE],
                                  responseName="mean"), "chain_means")
  save_table(as.data.frame.table(imp$chainVar[mi_items,,,drop=FALSE],
                                  responseName="variance"), "chain_variances")
  observed <- mi_estimates(raw, input$Country)
  dist_obs <- mi_distribution(raw, input$Country, fill, FALSE)
  save_table(dist_obs, "observed_country_categories")
  paired_obs <- paired_country(d, raw)
  save_table(paired_obs, "paired_observed")
  save_table(item_pairs(d,strata=FALSE),"items_observed")
  save_table(mean_scores(d),"scores_observed")
  item_draws <- score_draws <- paired <- estimates <- distributions <- vector("list", imp$m)
  for (h in seq_len(imp$m)) {
    # Convert ordered categories to the intended 1,2,3,4 values explicitly.
    comp <- mice::complete(imp, action=h)
    x <- vapply(comp[mi_items], function(z) as.integer(as.character(z)), integer(nrow(d)))
    stopifnot(all(x %in% 1:4), all(x[!fill] == raw[!fill]), all(rowSums(x) %in% 6:24))
    completed <- d
    completed[mi_items] <- as.data.frame(x)
    completed$Score <- rowMeans(x)
    item_draws[[h]] <- data.frame(imputation=h,item_pairs(completed,strata=FALSE))
    score_draws[[h]] <- data.frame(imputation=h,mean_scores(completed))
    paired[[h]] <- data.frame(imputation=h, paired_country(d,x))
    estimates[[h]] <- data.frame(imputation=h, mi_estimates(x, input$Country))
    distributions[[h]] <- data.frame(imputation=h, mi_distribution(x, input$Country, fill, TRUE))
  }
  # Average within-country point estimates across completions. Counts
  # can be fractional. Keep each draw to allow separate uncertainty analysis.
  save_table(do.call(rbind, paired),"paired_by_imputation")
  paired_mean <- paired_obs
  for (z in paired) stopifnot(identical(z$Country,paired_obs$Country),
                             identical(z$N,paired_obs$N))
  for (nm in setdiff(names(paired_mean),c("Region","Country","N"))) {
    paired_mean[[nm]] <- rowMeans(vapply(paired,function(z) z[[nm]],numeric(nrow(paired_obs))))
  }
  save_table(paired_mean,"paired_pooled")
  pool_draws <- function(draws,stem,cols) {
    save_table(do.call(rbind,draws),paste0(stem,"_by_imputation"))
    first <- draws[[1]]
    keys <- setdiff(names(first), c("imputation",cols))
    for (r in draws) stopifnot(identical(first[keys],r[keys]))
    for (nm in cols)
      first[[nm]] <- rowMeans(vapply(draws,function(r) r[[nm]],numeric(nrow(first))))
    first$imputation <- NULL
    save_table(first,paste0(stem,"_pooled"))
  }
  pool_draws(item_draws,"items",grep("^(Agree|Strong)_",names(item_draws[[1]]),value=TRUE))
  pool_draws(score_draws,"scores",c("Unweighted","Weighted","Difference_points"))
  tab <- do.call(rbind, estimates)
  save_table(tab, "by_imputation")
  save_table(do.call(rbind, distributions), "imputed_country_categories")
  summary <- lapply(seq_len(nrow(observed)), function(j) {
    a <- observed[j,]
    z <- tab[tab$measure == a$measure,]
    stopifnot(nrow(z) == 20L, all(z$clusters == 50L), all(z$n == 32787L))
    # Rubin's rules. Using n=50 and k=1 gives 49 complete-data cluster df.
    ps <- mice::pool.scalar(Q=z$estimate, U=z$variance, n=50L, k=1L)
    se <- sqrt(ps$t)
    delta <- qt(.975, df=ps$df) * se
    data.frame(method=method, measure=a$measure, unit=a$unit, observed_n=a$n,
               observed=a$estimate, observed_se=sqrt(a$variance), completed_n=z$n[1],
               pooled=ps$qbar, change=ps$qbar-a$estimate, within=ps$ubar, between=ps$b,
               variance=ps$t, se=se, df=ps$df, low=ps$qbar-delta, high=ps$qbar+delta,
               m=ps$m, iterations=iters, seed=seed)
  })
  pooled <- do.call(rbind, summary)
  stopifnot(all(is.finite(pooled$pooled)),all(is.finite(pooled$se)),nrow(paired_mean)==50L,
            sum(paired_mean$N)==32787L, all(paired_mean$Strong_n<=paired_mean$Agree_n),
            all(paired_mean$Agree_n<=paired_mean$N))
  save_table(data.frame(method, eligible_n=nrow(d), complete_n=sum(complete.cases(raw)),
    partial_n=sum(rowSums(fill)>0L), observed_cells=sum(!fill), imputed_cells=sum(fill),
    countries=nrow(paired_mean), imputations=imp$m, iterations=imp$iteration,
    events=NROW(imp$loggedEvents), ordinal_fallbacks=if (method=="polr") 0L else NA_integer_,
    observed_unchanged=TRUE), "validation")
  # M4H uses pooled.csv as the completion marker. Publish it last.
  tmp <- tempfile("pool-",tmpdir=dirname(outpath(paste0(tag,"pooled.csv"))))
  on.exit(unlink(tmp), add=TRUE)
  write.csv(pooled,tmp,fileEncoding="UTF-8",row.names=FALSE,na="")
  if (!file.rename(tmp,outpath(paste0(tag,"pooled.csv")))) stop("Cannot save pooled estimates.")
  message("Review events, trace plots and observed versus imputed frequencies in ", tag)
}
