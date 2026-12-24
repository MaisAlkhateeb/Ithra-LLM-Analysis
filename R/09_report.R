# Combine vector pages without rasterising the tables. Optional sections appear when they exist.
source("R/common.R")
local({
  # Keep optional sections keyed by file name so inserting a new page cannot
  # inadvertently make another required section optional.
  parts <- c(
    "Overview" = "Study overview",
    "M4D/paired_models" = "Weighted and unweighted estimates for both prevalence definitions",
    "M4D/paired_heatmap" = "Four-of-six agreement by country",
    "M4D/Figure_1_item_agreement" = "Overall agreement",
    "M4D/Agreement_by_region_age_gender" = "Regions, ages and genders",
    "M4D/Figure_A_global_ranking" = "Figure A | Global ranking",
    "M4D/Figure_B_countries_by_region" = "Figure B | Within regions",
    "M4D/Prevalence_comparison" = "Comparison with earlier studies",
    "M4E/reliability_and_dimension" = "Internal consistency and dimension",
    "Tables" = "Results tables",
    "M4F/association_figures" = "Response distributions and associations",
    "M4F/item_associations" = "Circular correlation plot",
    "M4F/R9_R12_forest" = "R9 and R12 by country",
    "M4G/gender_forest" = "Adjusted gender contrasts",
    "M4H/figure_10_item_probabilities" = "Exploratory probabilities",
    "M4H/figure_11_country_intercepts" = "Country effects",
    "M4G/hierarchical/predictive_checks" = "Hierarchical Bayesian model checks",
    "M4H/imputation_comparison" = "Imputation sensitivity",
    "M4D/Agreement_heatmaps" = "Country heatmaps"
  )
  optional <- c("M4G/hierarchical/predictive_checks","M4D/Prevalence_comparison","M4H/figure_10_item_probabilities",
                "M4H/figure_11_country_intercepts","M4H/imputation_comparison")
  keys <- names(parts)
  files <- file.path("output",paste0(keys,".pdf"))
  keep <- file.exists(files)
  missing <- !keep & !keys %in% optional
  if(any(missing)) stop("Missing report parts: ",paste(keys[missing],collapse=", "))
  refs <- file.path("input",c("AI_delegation_Fig2.csv","Gaming_Fig1.csv","Social_Fig2_private.csv"))
  if (!all(file.exists(refs))) keep[keys=="M4D/Prevalence_comparison"] <- FALSE
  # A PDF left by an earlier cohort must never enter a new analysis.
  if (!file.exists(outpath("M4H/predictive_summary.csv")))
    keep[startsWith(keys,"M4H/figure_")] <- FALSE
  h <- keys=="M4G/hierarchical/predictive_checks"
  if (keep[h]) {
    completed <- file.path("output","run_info","posterior-full.txt")
    folder <- dirname(files[h])
    deps <- file.path(folder,c(paste0("chain_",1:4,".rds"),"predictive_summary.csv"))
    if (!all(file.exists(c(deps,completed))) ||
        file.mtime(files[h])<max(file.mtime(deps)) ||
        file.mtime(completed)<file.mtime(files[h])) {
      keep[h] <- FALSE
      message("Skipped an incomplete or outdated hierarchical figure. Repeat posterior-full.")
    }
  }
  mi <- outpath("M4H/sensitivity.csv")
  if (keep[keys=="M4H/imputation_comparison"]) {
    valid <- FALSE
    if (file.exists(mi)) {
      tab <- csv_in(mi)
      valid <- identical(tab$measure,c(items,"Score")) && all(tab$eligible_n==32787) &&
               all(is.finite(tab$polr_pooled)) && all(is.finite(tab$pmm_pooled)) &&
               file.mtime(files[keys=="M4H/imputation_comparison"]) >= file.mtime(mi)
    }
    if (!isTRUE(valid)) {
      keep[keys=="M4H/imputation_comparison"] <- FALSE
      message("Skipped an outdated imputation figure. Run mi-plot after M4H to include current results.")
    }
  }
  manifest <- data.frame(title=unname(parts[keep]),path=files[keep])
  write_out(manifest,"Report_order.csv")
  out <- outpath("Ithra_Results.pdf")
  tmp <- tempfile(tmpdir="output",fileext=".pdf")
  on.exit(unlink(tmp))
  if (nzchar(Sys.which("pdfunite"))) {
    status <- system2("pdfunite",shQuote(c(manifest$path,tmp)))
    if (status!=0) stop("pdfunite did not finish.")
  } else {
    need("qpdf")
    qpdf::pdf_combine(manifest$path,output=tmp)
  }
  stopifnot(file.exists(tmp),file.size(tmp)>10000)
  if(!file.copy(tmp,out,overwrite=TRUE)) stop("Close the combined PDF before replacing it.")
  message("Saved ",out)
})
