# Exercise interrupted and uninterrupted samplers with synthetic ratings only.
source("R/common.R")
source("R/03b_core.R")
need("mice")
local({
  set.seed(217L)
  n <- 180L
  z <- as.data.frame(matrix(sample(1:4, 6*n, replace=TRUE),ncol=6))
  names(z) <- mi_items
  for (j in seq_along(mi_items)) z[seq.int(j,n,11L),j] <- NA_integer_
  z$Country <- factor(rep(1:3, length.out=n))
  pm <- matrix(0L,ncol(z),ncol(z),dimnames=list(names(z),names(z)))
  pm[mi_items,] <- 1L
  diag(pm) <- 0L
  ids <- seq_len(n)
  for (method in c("polr","pmm")) {
    input <- z
    if (method=="polr") input[mi_items] <- lapply(input[mi_items], ordered, levels=1:4)
    opts <- list(data=input, method=setNames(c(rep(method,6),""),names(z)),
                 predictorMatrix=pm,where=is.na(input),m=2L,maxit=3L,seed=573L,printFlag=FALSE)
    extra <- if (method=="polr") list(polr.to.loggedEvents=TRUE,nnet.MaxNWts=5000L) else
      list(donors=5L,matchtype=1L)
    standard <- mi_sample(mice::mice,c(opts,extra))
    path <- tempfile()
    # Abort immediately after the first atomic write, as a time limit would.
    paused <- tryCatch(withCallingHandlers(mi_fit(opts,method,ids,path,invisible),
      message=function(msg) {
        if (startsWith(conditionMessage(msg),paste("Saved",method,"iteration 1 ")))
          stop("simulated interruption")
      }), error=conditionMessage)
    stopifnot(identical(paused,"simulated interruption"),readRDS(path)$imp$iteration==1)
    refuses <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
    changed <- opts
    changed$data$Country[1] <- "2"
    stopifnot(refuses(mi_fit(opts,method,rev(ids),path,invisible)),
              refuses(mi_fit(changed,method,ids,path,invisible)))
    changed <- opts
    changed$seed <- 99L
    stopifnot(refuses(mi_fit(changed,method,ids,path,invisible)))
    resumed <- mi_fit(opts,method,ids,path,invisible)
    stopifnot(identical(resumed$imp,standard$imp),
              identical(resumed$lastSeedValue,standard$lastSeedValue),
              identical(resumed$chainMean,standard$chainMean),
              identical(resumed$chainVar,standard$chainVar))
    if (method=="polr") {
      resumed$loggedEvents <- data.frame(out="polr falls back to multinom")
      stopifnot(refuses(mi_validate_fit(resumed,opts,method,invisible)))
    }
    unlink(path)
  }
  message("PASS. Both resumed MI streams reproduce uninterrupted draws. Mismatches and fallback were rejected.")
})
