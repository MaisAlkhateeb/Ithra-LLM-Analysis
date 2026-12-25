# Each stage runs in its own R process. The same people and the same observed
# item pairs contribute at every step of a given multi-group comparison.
source("R/common.R")
source("R/05_ordinal_functions.R")
inv_equal <- list(Configural=character(0), Thresholds="thresholds",
                  Thresholds_and_loadings=c("thresholds","loadings"))
inv_names <- c("inv-configural","inv-thresholds","inv-loadings")
inv_path <- function(mode) {
  stopifnot(mode %in% c("pairwise","complete"))
  paste0("M4E/fy27/",mode,"/")
}

inv_input <- function(mode) {
  d <- study()
  x <- responses(d)
  stopifnot(nrow(d)==32787L, all(d$Eligible & d$Yes & d$AgeOK),
            all(d$Age %in% 18:84), !anyNA(d$ID), !anyDuplicated(d$ID),
            length(unique(d$Country))==50L, all(d$Blank==0),
            all(rowSums(is.na(x))==d$DK), all(rowSums(!is.na(x))==d$Valid),
            all(d$DK %in% 0:2), sum(d$DK==1)==2190L, sum(d$DK==2)==522L,
            sum(!is.na(x))==193488L, sum(complete.cases(x))==30075L)
  keep <- if (mode=="complete") complete.cases(x) else rep(TRUE,nrow(x))
  # Fix group order across processes and locales, including the reference group.
  g <- as.character(d$Country[keep])
  z <- data.frame(Country=factor(g,levels=unique(g)),x[keep,,drop=FALSE])
  list(z=z, ids=d$ID[keep], mode=mode, R=R.version.string,
       versions=vapply(c("lavaan","semTools"),function(p) as.character(packageVersion(p)),""))
}

inv_counts <- function(z) {
  groups <- split(seq_len(nrow(z)),z$Country)
  pairs <- do.call(rbind,lapply(names(groups),function(g) {
    a <- !is.na(as.matrix(z[groups[[g]],llm_items]))
    n <- crossprod(a)[t(ipairs)]
    data.frame(Country=g,Pair=pair_ids,Group_n=nrow(a),Pair_n=n,Coverage=n/nrow(a))
  }))
  counts <- category_counts(z)
  names(counts)[names(counts)=="Complete"] <- "Group_n"
  counts$Answered <- ave(counts$Count,counts$Country,counts$Item,FUN=sum)
  counts$DK <- counts$Group_n-counts$Answered
  list(counts=counts,pairs=pairs)
}

inv_fit <- function(z, name, mode) {
  stopifnot(name %in% names(inv_equal),mode %in% c("pairwise","complete"))
  missing <- if(mode=="complete") "listwise" else "pairwise"
  syntax <- semTools::measEq.syntax(
      configural.model=paste("Relational =~",paste(llm_items,collapse=" + ")),
      data=z, group="Country", group.equal=inv_equal[[name]],
      ID.fac="std.lv", ID.cat="Wu.Estabrook.2016", parameterization="theta",
      ordered=llm_items, estimator="WLSMV", missing=missing)
  # semTools supplies the identification constraints. Avoid building a large
  # explicit matrix of simple equalities when parameters have the same label.
  message("Fitting ",name," with ",nrow(z)," rows, missing = ",missing)
  fit <- lavaan::cfa(as.character(syntax),data=z,group="Country",ordered=llm_items,
                     estimator="WLSMV",parameterization="theta",missing=missing,
                     ceq.simple=TRUE)
  get <- function(k) lavaan::lavInspect(fit,k)
  if (!isTRUE(get("converged")) || !isTRUE(get("post.check")))
    stop(name," failed convergence or admissibility checks.")
  labels <- get("group.label")
  ns <- get("nobs")
  coverage <- get("coverage")
  stopifnot(identical(get("options")$missing,missing), setequal(labels,levels(z$Country)),
            length(ns)==length(labels),sum(ns)==nrow(z))
  res <- lavaan::lavResiduals(fit,type="cor.bentler",summary=FALSE,zstat=FALSE,se=FALSE)
  residuals <- do.call(rbind,lapply(seq_along(labels),function(i) {
    g <- labels[i]
    a <- !is.na(as.matrix(z[z$Country==g,llm_items]))
    stopifnot(ns[i]==nrow(a),
              max(abs(coverage[[i]][llm_items,llm_items]-crossprod(a)/nrow(a))) < 1e-8)
    m <- res[[i]]$cov[llm_items,llm_items]
    data.frame(Model=name,Country=g,Pair=pair_ids,Residual=m[t(ipairs)])
  }))
  # Scaled statistics remain defined under equality constraints on thresholds.
  vals <- c("chisq.scaled","df.scaled","pvalue.scaled","cfi.scaled","tli.scaled","rmsea.scaled","srmr")
  fm <- lavaan::fitMeasures(fit,fit.measures=vals)
  ng <- length(labels)
  expected <- 9*ng + (ng-1)*c(Configural=0,Thresholds=6,Thresholds_and_loadings=11)[[name]]
  stopifnot(all(is.finite(fm[vals])),fm["df.scaled"]==expected,
            all(is.finite(residuals$Residual)), nrow(residuals)==ng*15L)
  row <- data.frame(Model=name,Sample=mode,N=sum(ns),Groups=ng,Converged=TRUE,
                    Admissible=TRUE,Iterations=get("iterations"),t(as.numeric(fm[vals])),
                    Max_abs_residual=max(abs(residuals$Residual)),
                    Residuals_over_0.10=sum(abs(residuals$Residual)>.10))
  names(row)[seq_along(vals)+7L] <- vals
  pars <- lavaan::parameterEstimates(fit)
  pars <- pars[pars$op %in% c("=~","|") & pars$group>0L,]
  pars$Country <- labels[pars$group]
  list(summary=row, residuals=residuals, parameters=as.data.frame(pars),
       syntax=as.character(syntax))
}

inv_run <- function(stage,mode=Sys.getenv("ITHRA_INV_SAMPLE","pairwise")) {
  need(c("lavaan","semTools"))
  tag <- inv_path(mode)
  input <- inv_input(mode)
  k <- match(stage,inv_names)
  stopifnot(!is.na(k))
  name <- names(inv_equal)[k]
  a <- inv_counts(input$z)
  emit <- function(x,fn) write_out(x,paste0(tag,fn,".csv"))
  emit(a$counts,"categories")
  emit(a$pairs,"pair_denominators")
  if (any(a$counts$Count==0) || any(a$pairs$Pair_n==0))
    stop("Empty category or item pair. Review denominators before fitting.")
  if (any(a$counts$Count<5)) warning("Sparse category. Examine thresholds before interpreting.")
  file <- function(i) cache(paste0("invariance_",mode,"_",inv_names[i]))
  read <- function(i) {
    if (!file.exists(file(i))) stop("Run ",inv_names[i]," first in the same sample.")
    val <- readRDS(file(i))
    if (!identical(val$input,input) || !identical(val$stage,inv_names[i]))
      stop("Incompatible data or package versions. Start in a fresh worktree.")
    val$result
  }
  result <- lapply(seq_len(k-1L),read)
  if (file.exists(file(k))) {
    result[[k]] <- read(k)
    message("Reusing matched ",name," checkpoint.")
  } else {
    log <- outpath(paste0(tag,stage,"_messages.txt"))
    writeLines(paste("Started",name,format(Sys.time(),tz="UTC",usetz=TRUE)),log)
    diagnostic <- function(cnd) cat(conditionMessage(cnd),"\n",file=log,append=TRUE)
    obj <- withCallingHandlers(inv_fit(input$z,name,mode),warning=diagnostic,error=diagnostic)
    tmp <- tempfile(tmpdir=dirname(file(k)))
    on.exit(unlink(tmp),add=TRUE)
    saveRDS(list(input=input,stage=stage,result=obj),tmp)
    stopifnot(file.rename(tmp,file(k)))
    result[[k]] <- obj
    cat("Converged and admissible. Group sizes and item-pair coverage verified.\n",file=log,append=TRUE)
  }
  emit(result[[k]]$parameters,paste0(stage,"_parameters"))
  writeLines(result[[k]]$syntax,outpath(paste0(tag,stage,"_syntax.txt")))
  rows <- do.call(rbind,lapply(result,"[[","summary"))
  for (v in c("cfi.scaled","tli.scaled","rmsea.scaled","srmr"))
    rows[[paste0("Change_",v)]] <- c(NA_real_,diff(rows[[v]]))
  loc <- do.call(rbind,lapply(result,"[[","residuals"))
  emit(loc,"invariance_residuals")
  emit(loc[abs(loc$Residual)>.10,,drop=FALSE],"residuals_for_review")
  emit(rows,"measurement_invariance")
  print(rows,row.names=FALSE)
  message("Review local residuals and changes from the previous model before interpreting invariance.")
}
