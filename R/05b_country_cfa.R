# Optional, potentially long. Run separately after M4B in a fresh R session.
# Ordinal one-factor CFA. WLSMV is a fitting method. It uses no survey weights.
source("R/common.R")
source("R/05_ordinal_functions.R")
need("lavaan")
need("semTools")
d <- study()
x <- responses(d)
ok <- complete.cases(x)
z <- data.frame(Country = factor(d$Country[ok]), x[ok, , drop = FALSE])
groups <- split(seq_len(nrow(z)), z$Country)
freq <- category_counts(z)
write_out(freq, "M4E/cfa_category_counts.csv")
if (any(freq$Count == 0)) stop("At least one empty category. Review cfa_category_counts.csv before fitting.")
if (any(freq$Count < 5)) warning("Sparse categories. Check thresholds and residuals before interpretation.")
model <- paste("Relational =~", paste(llm_items, collapse = " + "))
indices <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.scaled", "tli.scaled",
             "rmsea.scaled", "srmr", "cfi.robust", "tli.robust", "rmsea.robust")
# Preserve warnings and failed fits instead of silently dropping a country.
fit_one <- function(label, dat, fit_function) {
  alerts <- character()
  row <- data.frame(Model = label, N = nrow(dat), Converged = FALSE, Admissible = FALSE,
                    matrix(NA_real_, 1, length(indices), dimnames = list(NULL, indices)),
                    Max_abs_residual = NA_real_, Notes = "")
  f <- NULL
  local_rows <- NULL
  withCallingHandlers(tryCatch({
    f <- fit_function()
    row$Converged <- isTRUE(lavaan::lavInspect(f, "converged"))
    if (row$Converged) {
      row$Admissible <- isTRUE(lavaan::lavInspect(f, "post.check"))
      vals <- lavaan::fitMeasures(f, fit.measures = indices)
      for (nm in intersect(indices, names(vals))) row[[nm]] <- unname(vals[nm])
      res <- lavaan::lavResiduals(f, type = "cor.bentler", summary = FALSE)
      if (!is.null(res$cov)) res <- setNames(list(res), label)
      if (is.null(names(res))) names(res) <- lavaan::lavInspect(f, "group.label")
      local_rows <- do.call(rbind, lapply(seq_along(res), function(i) {
        m <- res[[i]]$cov[llm_items, llm_items]
        data.frame(Model = label, Country = names(res)[i], Pair = pair_ids, Residual = m[t(ipairs)])
      }))
      row$Max_abs_residual <- max(abs(local_rows$Residual))
    }
  }, error = function(e) {alerts <<- c(alerts, conditionMessage(e))}),
  warning = function(w) {
    alerts <<- c(alerts, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  row$Notes <- paste(unique(alerts), collapse = " | ")
  list(summary = row, residuals = local_rows)
}
country <- list()
for (g in names(groups)) {
  message("CFA in ", g)
  dat <- z[groups[[g]], llm_items, drop = FALSE]
  country[[g]] <- fit_one(g, dat, function() lavaan::cfa(model, data = dat,
    ordered = llm_items, estimator = "WLSMV", parameterization = "theta", std.lv = TRUE))
}
country_rows <- do.call(rbind, lapply(country, function(x) x$summary))
write_out(country_rows, "M4E/cfa_country_fit.csv")
loc <- do.call(rbind, lapply(country, function(x) x$residuals))
if (!is.null(loc)) write_out(loc, "M4E/cfa_country_residuals.csv")
if (!all(country_rows$Converged & country_rows$Admissible)) {
  stop("Review country CFA failures or inadmissible estimates before fitting the multi-group models.")
}
# Wu and Estabrook identification for ordered responses. Hold constant the
# sample, ordinal categories, parameterisation and estimator across these fits.
stages <- list(Configural = character(0), Thresholds = "thresholds",
               Thresholds_and_loadings = c("thresholds", "loadings"))
fits <- list()
for (s in names(stages)) {
  message("Multi-group model ", s)
  fits[[s]] <- fit_one(s, z, function() semTools::measEq.syntax(
      configural.model = model, data = z, group = "Country", group.equal = stages[[s]],
      ID.fac = "std.lv", ID.cat = "Wu.Estabrook.2016", parameterization = "theta",
      ordered = llm_items, estimator = "WLSMV", return.fit = TRUE))
  fit_table <- do.call(rbind, lapply(fits, function(x) x$summary))
  for (n in indices[-(1:3)]) fit_table[[paste0("Change_", n)]] <- c(NA_real_, diff(fit_table[[n]]))
  write_out(fit_table, "M4E/measurement_invariance.csv")
  loc <- do.call(rbind, lapply(fits, function(x) x$residuals))
  if (!is.null(loc)) write_out(loc, "M4E/invariance_residuals.csv")
  if (!all(fit_table$Converged & fit_table$Admissible)) stop("Inspect multi-group output before imposing more constraints.")
  gc()
}
message("Changes are constrained minus previous fit. Review local misfit and warnings. This sequence alone cannot authorise country rankings or latent-mean comparisons.")
