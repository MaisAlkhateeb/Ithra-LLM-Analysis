# M4C functions. The two entry points run independently. No scores are imputed.
mi_items <- paste0("R", 7:12)
mi_get <- function(d) {
  x <- as.matrix(d[mi_items])
  mask <- is.na(x)
  # The observed-data audit in M4A-C establishes that the only missing
  # responses in this eligible set are explicit "Don't know" selections.
  stopifnot(nrow(d) == 33102L, !anyNA(d$ID), !anyDuplicated(d$ID),
            all(x[!mask] %in% 1:4), sum(mask) == 4343L,
            sum(rowSums(mask) > 0L) == 3027L, all(rowSums(mask) < 6L),
            all(d$Age >= 18 & d$Age <= 85), length(unique(d$Country)) == 50L)
  stopifnot(all(c("DK","Blank","Eligible","Yes","AgeOK") %in% names(d)),
            all(d$DK == rowSums(mask)), all(d$Blank == 0), all(d$Eligible & d$Yes & d$AgeOK))
  z <- d[mi_items]
  z$Age <- d$Age
  for (s in c("Gender", "Education", "Country")) {
    if (anyNA(d[[s]]) || any(!nzchar(trimws(as.character(d[[s]])))))
      stop("Incomplete predictor ", s, ". Preserve refusal categories and inspect the source.")
    z[[s]] <- factor(d[[s]])
  }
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
  dat <- cbind(100 * (x >= 3L), Total=rowSums(x))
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
mi_run <- function(method) {
  stopifnot(method %in% c("polr", "pmm"))
  need("mice")
  if (utils::packageVersion("mice") < "3.15.0")
    stop("Use mice 3.15.0 or later and record the installed version.")
  d <- study()
  input <- mi_get(d)
  raw <- as.matrix(input[mi_items])
  fill <- is.na(raw)
  if (method == "polr") input[mi_items] <- lapply(input[mi_items], ordered, levels=1:4)
  meth <- setNames(rep("", ncol(input)), names(input))
  meth[mi_items] <- method
  pm <- matrix(0L, ncol(input), ncol(input), dimnames=list(names(input), names(input)))
  pm[mi_items,] <- 1L
  diag(pm) <- 0L
  iters <- as.integer(Sys.getenv("ITHRA_MI_ITER", "20"))
  stopifnot(is.finite(iters), iters >= 20L)
  tag <- paste0("M4C/", method, "_m20_iter", iters, "/")
  save_table <- function(z, fn) write_out(z, paste0(tag, fn, ".csv"))
  if (file.exists(outpath(paste0(tag, "pooled.csv"))))
    stop("This analysis already exists. Archive the folder or choose more iterations before rerunning.")
  seed <- if (method=="polr") 20261225L else 20261226L
  save_table(data.frame(method, m=20, iters, seed, R=R.version.string,
                        mice=as.character(utils::packageVersion("mice"))), "settings")
  save_table(data.frame(outcome=rownames(pm), pm, row.names=NULL), "predictors_planned")
  # No subject ID, weights, total scores, or derived endorsements enter any model.
  # PMM uses numeric responses; polr uses ordered factors. Keep the trials separate.
  opts <- list(data=input, method=meth, predictorMatrix=pm, where=is.na(input),
               m=20L, maxit=iters, seed=seed, printFlag=TRUE)
  if (method=="pmm") {
    opts$donors <- 5L
    opts$matchtype <- 1L
  } else {
    opts$polr.to.loggedEvents <- TRUE
    opts$nnet.MaxNWts <- 5000L
  }
  imp <- do.call(mice::mice, opts)
  saveRDS(list(ids=d$ID, imp=imp), outpath(paste0(tag, "imputations_private.rds")))
  save_table(data.frame(outcome=rownames(imp$predictorMatrix),
                        imp$predictorMatrix, row.names=NULL), "predictors_used")
  ev <- imp$loggedEvents
  if (is.null(ev)) ev <- data.frame(note="No events logged by mice")
  save_table(ev, "events")
  if (!is.null(imp$loggedEvents)) warning("Review all imputation events, including any predictor exclusions.")
  if (method=="polr" && any(grepl("fallback|multinom", unlist(ev), ignore.case=TRUE)))
    stop("mice logged a fallback from ordinal regression. Inspect events before pooling.")
  if (any(imp$method[mi_items] != method)) stop("An item changed method. Review the event log.")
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
  estimates <- distributions <- vector("list", imp$m)
  for (h in seq_len(imp$m)) {
    # Convert ordered categories to the intended 1,2,3,4 values explicitly.
    comp <- mice::complete(imp, action=h)
    x <- vapply(comp[mi_items], function(z) as.integer(as.character(z)), integer(nrow(d)))
    stopifnot(all(x %in% 1:4), all(x[!fill] == raw[!fill]), all(rowSums(x) %in% 6:24))
    estimates[[h]] <- data.frame(imputation=h, mi_estimates(x, input$Country))
    distributions[[h]] <- data.frame(imputation=h, mi_distribution(x, input$Country, fill, TRUE))
  }
  tab <- do.call(rbind, estimates)
  save_table(tab, "by_imputation")
  save_table(do.call(rbind, distributions), "imputed_country_categories")
  summary <- lapply(seq_len(nrow(observed)), function(j) {
    a <- observed[j,]
    z <- tab[tab$measure == a$measure,]
    stopifnot(nrow(z) == 20L, all(z$clusters == 50L), all(z$n == 33102L))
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
  save_table(do.call(rbind, summary), "pooled")
  message("Review events, trace plots and observed versus imputed frequencies in ", tag)
}
