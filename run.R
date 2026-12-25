# Run one named stage. This launcher never installs packages or publishes files.
local({
  if (!file.exists("config/columns.csv")) stop("Open Ithra.Rproj or start in the Ithra_R folder.")
  jobs <- list(
    M4A = "01_M4A_selection",
    M4B = c("02_M4B_coding","02q_wording"),
    Excel = "02x_excel",
    M4C = "03a_missing",
    "MI-ordinal" = "03b_ordinal",
    "MI-pmm" = "03b_pmm",
    M4D = c("04m_models","04_prevalence","04b_figures","04c_comparison","04w_weight_check"),
    comparison = "04e_export",
    models = "04m_models",
    workbook = "04x_models",
    weights = c("04m_models","04w_weight_check"),
    verify = "../tests/paired",
    M4E = "05a_psychometrics",
    CFA = "05b_country_cfa",
    "refit-check" = c("../tests/mi_fresh","../tests/invariance"),
    "inv-configural" = "05c_invariance",
    "inv-thresholds" = "05c_invariance",
    "inv-loadings" = "05c_invariance",
    "refit-verify" = "08o_verify_refits",
    M4F = c("06a_associations","06b_R9_R12"),
    bootstrap = "06c_country_bootstrap",
    figures = "06d_figures",
    adjusted = "07d_paired_adjusted",
    M4G = c("07a_gender","07c_gender_figure"),
    bayes = "07b_bayesian",
    "bayes-check" = c("../tests/hierarchical","../tests/threshold"),
    "bayes-1a" = c("07f_bayes_fit","08f_hierarchical_checks","08g_hierarchical_holdout"),
    "bayes-1b" = "07h_strong",
    "bayes-2a" = "07i_threshold",
    "bayes-2b" = "07i_threshold",
    "bayes-compare" = "08h_prediction",
    "item-check" = c("../tests/slopes","../tests/item_revision","../tests/joint"),
    "item-v2-1a" = "08k_item_revision",
    "item-v2-1b" = "08k_item_revision",
    "item-v3-1a" = "08k_item_revision",
    "item-v3-1b" = "08k_item_revision",
    "item-v4-1a" = "08n_joint",
    "item-v4-1b" = "08n_joint",
    "item-compare" = "08l_item_comparison",
    "bayes-full" = "07f_bayes_fit",
    "posterior-full" = "08f_hierarchical_checks",
    "bayes-holdout" = "08g_hierarchical_holdout",
    M4H = "08a_sensitivity",
    posterior = c("08b_posterior","08d_model_figures"),
    mixed = "08c_mixed",
    "mi-plot" = "08e_imputation_figure",
    tables = "09_tables",
    report = c("09_overview","09_report"),
    check = "../tests/check"
  )
  stage <- getOption("ithra.stage", Sys.getenv("ITHRA_STAGE", ""))
  args <- commandArgs(trailingOnly=TRUE)
  if (!nzchar(stage) && length(args)) stage <- args[1L]
  if (!nzchar(stage) || stage=="list") {
    message("Rscript --vanilla run.R <stage>\n",paste(names(jobs),collapse="  "))
  } else {
    if (!(stage %in% names(jobs))) stop("Unknown stage. Run Rscript run.R list")
    oldmask <- Sys.umask("0077")
    on.exit(Sys.umask(oldmask),add=TRUE)
    if (.Platform$OS.type=="unix" && !l10n_info()[["UTF-8"]])
      warning("Use a UTF-8 locale to preserve survey labels.")
    dir.create("output/run_info", recursive=TRUE, showWarnings=FALSE)
    t0 <- Sys.time()
    for (part in jobs[[stage]]) {
      path <- file.path("R",paste0(part,".R"))
      message("Running ",stage,"  ",path)
      source(path, local=.GlobalEnv, encoding="UTF-8")
    }
    if (startsWith(stage,"inv-")) inv_run(stage)
    if (stage=="bayes-1b") {
      strong_fit()
      strong_fit(holdout=TRUE)
    }
    if (stage %in% c("bayes-2a","bayes-2b")) threshold_run(toupper(sub("bayes-","",stage,fixed=TRUE)))
    if (stage=="bayes-compare") compare_four()
    if (grepl("^item-v[234]-1[ab]$",stage))
      iv_run(toupper(substr(stage,9,10)),substr(stage,6,7))
    if (stage=="item-compare") iv_compare()
    log <- c(paste("Completed", stage),paste("Started", format(t0,tz="UTC",usetz=TRUE)),
             paste("Finished",format(Sys.time(),tz="UTC",usetz=TRUE)),capture.output(sessionInfo()))
    writeLines(log, file.path("output/run_info",paste0(stage,".txt")))
    message("Finished ",stage,". Results are in output/.")
  }
})
