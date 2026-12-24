# Voluntary setup. Run on a login node that permits package installation.
local({
  groups <- list(excel="zip",import="readxl",impute="mice",cfa=c("lavaan","semTools"),
                 mixed="lme4",report="qpdf",bayes=c("Rcpp","posterior"))
  args <- commandArgs(trailingOnly=TRUE)
  if (!length(args)) args <- names(groups)
  if (!all(args %in% names(groups))) stop("Choose groups from ",paste(names(groups),collapse=", "))
  wanted <- unique(unlist(groups[args],use.names=FALSE))
  missing <- wanted[!vapply(wanted,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))]
  if (length(missing)) {
    if (file.access(.libPaths()[1],2)!=0) {
      p <- path.expand(Sys.getenv("R_LIBS_USER"))
      if(!nzchar(p) || grepl(.Platform$path.sep,p,fixed=TRUE)) stop("Set R_LIBS_USER to one writable folder.")
      dir.create(p,recursive=TRUE,showWarnings=FALSE)
      .libPaths(c(p,.libPaths()))
    }
    install.packages(missing,repos=Sys.getenv("ITHRA_CRAN","https://cloud.r-project.org"))
  }
  for (p in wanted) {
    if(!requireNamespace(p,quietly=TRUE)) stop("Install ",p," with your server administrator.")
    message(p," ",packageVersion(p))
  }
})
