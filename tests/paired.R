# Independent reconstruction from provider codes, without using oriented ratings.
source("R/common.R")
source("R/04p_paired.R")
local({
  r <- get_cache("source")
  z <- as.matrix(r[raw_items])
  d <- study(weights=TRUE,full=TRUE)
  ok <- !is.na(z) & z>=1 & z<=4
  yes <- ok & z<=2
  strong <- ok & z==1
  users <- r$QAGE %in% 18:84 & r$Q2023ET8_NEW %in% 1
  cohort <- users & rowSums(ok)>=4
  stopifnot(identical(d$ID,r$UniqueID), all(cohort==d$Eligible),
            sum(cohort)==32787, sum(users)==33193,
            sum(users & rowSums(ok) %in% 1:3)==314, sum(users & rowSums(ok)==0)==92,
            all(d$Valid==rowSums(ok)),sum(d$DK[cohort])==3234,
            all(is.finite(d$Weight[cohort]) & d$Weight[cohort]>0))
  z[!ok] <- NA_real_
  stopifnot(max(abs(5-rowMeans(z[cohort,],na.rm=TRUE)-d$Score[cohort]))<1e-12)
  read <- function(s) csv_in(outpath(paste0("M4D/paired_",s,".csv")))
  # Equal-country references, in percentage points. These are not pooled rates.
  o <- read("overall")
  cols <- c("Agree_unweighted_pct","Agree_weighted_pct","Strong_unweighted_pct","Strong_weighted_pct")
  stopifnot(nrow(o)==1L,o$N==32787L,o$Agree_n==15869L,o$Strong_n==4093L,
            max(abs(unlist(o[cols])-c(46.81,46.97,11.35,11.39)))<0.005)
  i <- read("items")
  alt <- read("items_all_users")
  t <- read("country")
  checks <- function(tbl,index,a,b) {
    w <- d$Weight[index]
    calc <- function(y) {
      u <- 100*sum(y[index])/sum(index)
      v <- 100*sum(w[y[index]])/sum(w)
      c(sum(y[index]),u,v,v-u)
    }
    fields <- c("N",paste0("Agree_",c("n","unweighted_pct","weighted_pct","difference_pp")),
                     paste0("Strong_",c("n","unweighted_pct","weighted_pct","difference_pp")))
    stopifnot(nrow(tbl)==1, tbl$N==sum(index),sum(index)>0,
              max(abs(unlist(tbl[fields])-c(sum(index),calc(a),calc(b))))<1e-8)
  }
  stopifnot(nrow(t)==50,!anyDuplicated(t$Country),nrow(i)==58*6,
            all(table(regions$Region) %in% c(2,3,7,8,10,12)))
  for (country in unique(d$Country)) {
    sel <- d$Country==country
    checks(t[t$Country==country,],cohort & sel,rowSums(yes)>=4,rowSums(strong)>=4)
    for (k in 1:6) {
      w <- sel & ok[,k]
      checks(i[i$Country==country & i$Item==items[k],],cohort & w,yes[,k],strong[,k])
      checks(alt[alt$Country==country & alt$Item==items[k],],users & w,yes[,k],strong[,k])
    }
  }
  cols <- grep("_(pct|pp)$",names(t),value=TRUE)
  validate <- function(x) {
    for(j in which(x$Level!="Country")) {
      y <- x[x$Level=="Country" & (x$Region[j]=="All" | x$Region==x$Region[j]),]
      stopifnot(sum(y$N)==x$N[j], max(abs(colMeans(y[cols])-unlist(x[j,cols])))<1e-8)
    }
  }
  for(nm in items) {
    validate(i[i$Item==nm,])
    validate(alt[alt$Item==nm,])
  }
  t$Level <- "Country"
  validate(rbind(t,read("region")[names(t)],read("overall")[names(t)]))
  # Exactly four endorsements suffice. Four valid ratings alone do not.
  trial <- d[which(cohort)[1:4],]
  v <- rbind(c(3,3,3,3,NA,NA),c(4,4,4,2,NA,NA),c(4,4,4,4,1,1),c(4,4,4,NA,NA,NA))
  trial$Valid <- rowSums(!is.na(v))
  e <- paired_rows(trial,v)
  stopifnot(identical(e$Agree,c(TRUE,FALSE,TRUE)), identical(e$Strong,c(FALSE,FALSE,TRUE)))
  message("PASS. Both models agree with raw codes in all 50 countries. Country averages, DK, age and threshold checks passed.")
})
