# Run from the project folder in RStudio or via Rscript R/<file>.R.
# The paired analysis reads weight values from the private cache.
options(stringsAsFactors=FALSE, scipen=99, warnPartialMatchDollar=TRUE)
if (!file.exists("config/columns.csv")) stop("Open Ithra.Rproj, or change directory to the Ithra_R folder.")
need <- function(pkg) {
  for (p in pkg) if(!requireNamespace(p, quietly=TRUE))
    stop("Package required: ",p,". Run install.packages('",p,"') first.")
}
outpath <- function(name) {
  p <- file.path("output",name)
  dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE)
  p
}
write_out <- function(x,name) {
  path <- outpath(name)
  write.csv(x,path, fileEncoding="UTF-8", row.names=FALSE,na="")
  invisible(path)
}
csv_in <- function(path,...) read.csv(path,fileEncoding="UTF-8",check.names=FALSE,na.strings="",...)
config <- csv_in("config/columns.csv")
regions <- csv_in("config/regions.csv")
raw_items <- paste0("Q2026_LLMDEPENDr",7:12)
items <- paste0("R",7:12)
age_breaks <- c(18,25,35,45,55,65,85,Inf)
age_names <- c("18-24","25-34","35-44","45-54","55-64","65-84","85+")
ages <- function(x) as.character(cut(x,breaks=age_breaks,labels=age_names,right=FALSE))
pct <- function(num,den) {ans <- 100*num/den; ans[!is.finite(ans)] <- NA_real_; ans}
cache <- function(name) {dir.create("_cache/fy27",recursive=TRUE,showWarnings=FALSE); file.path("_cache/fy27",paste0(name,".rds"))}
put <- function(x,name) saveRDS(x,cache(name),compress=FALSE)
get_cache <- function(name) {
  if(!file.exists(cache(name))) stop("Missing ",name,". Run the preceding preparation stage first.")
  readRDS(cache(name))
}
study <- function(weights=FALSE,full=FALSE) {
  d <- get_cache("study")
  if(weights) {
    w <- get_cache("weight")
    stopifnot(identical(w$ID,d$ID))
    d <- cbind(d,w[setdiff(names(w),"ID")])
  }
  if(!full) d <- d[d$Eligible,,drop=FALSE]
  rownames(d) <- NULL
  d
}
by_slice <- function(d,cols,fun){
  key <- do.call(paste,c(d[cols],sep="\r"))
  pieces <- lapply(split(seq_len(nrow(d)),key),function(ix) {
    part <- d[ix,,drop=FALSE]
    val <- as.data.frame(fun(part),stringsAsFactors=FALSE)
    cbind(part[rep(1,nrow(val)),cols,drop=FALSE],val)
  })
  z <- do.call(rbind,pieces); rownames(z) <- NULL; z
}
