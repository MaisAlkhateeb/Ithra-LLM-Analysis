# A small integration test with genuine DK patterns. No private data are saved.
source("R/05c_invariance.R")
local({
  all <- inv_input("pairwise")$z
  cc <- inv_input("complete")$z
  stopifnot(nrow(all)==32787, nrow(cc)==30075, !anyNA(cc))
  ct <- inv_counts(all)
  stopifnot(nrow(ct$pairs)==750, nrow(ct$counts)==1200, sum(ct$counts$Count)==193488,
            all(range(tapply(ct$pairs$Pair_n,ct$pairs$Pair,sum))==c(31344,32171)))
  for (mode in c("pairwise","complete")) {
    src <- if(mode=="pairwise") all else cc
    z <- droplevels(src[src$Country %in% c("Canada","Germany","Japan"),])
    stopifnot(nlevels(z$Country)==3L, anyNA(z)==(mode=="pairwise"))
    for (nm in names(inv_equal)) {
      val <- inv_fit(z,nm,mode)
      stopifnot(val$summary$N==nrow(z),nrow(val$residuals)==45L,
                nrow(val$parameters)==72L,all(is.finite(val$parameters$est)))
    }
  }
  message("PASS. Denominators and six small ordinal fits checked.")
})
