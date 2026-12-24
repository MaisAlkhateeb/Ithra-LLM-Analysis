# Shared M4D routines. Source via 04_prevalence.R or 04w_weight_check.R.
# d contains analytic ratings 1..4 in increasing order of agreement and NA for DK.
m4d_items <- paste0("R", 7:12)
m4d_bands <- age_names[1:6]
m4d_genders <- c("Male","Female")
m4d_focus <- c("Egypt","India","Nigeria")

m4d_setup <- function(d) {
  d <- as.data.frame(d)
  d$Country <- as.character(d$Country)
  d$Region <- as.character(d$Region)
  d$Gender <- as.character(d$Gender)
  d$AgeGroup <- ages(d$Age)
  ratings <- as.matrix(d[m4d_items])
  stopifnot(nrow(d) == 32787L, !anyDuplicated(d$ID), !anyNA(d$ID),
            !anyNA(d$Region), !anyNA(d$Country), all(nzchar(d$Region)), all(nzchar(d$Country)),
            length(unique(d$Country)) == 50L, length(unique(d$Region)) == 7L,
            all(d$Gender %in% m4d_genders), all(d$Age >= 18 & d$Age <= 84),
            all(!is.na(d$AgeGroup)), is.numeric(ratings),
            all(is.na(ratings) | ratings %in% 1:4),
            all(rowSums(!is.na(ratings)) >= 4L), sum(!is.na(ratings)) == 193488L,
            all(colSums(table(d$Region,d$Country) > 0L) == 1L))
  d
}

# Generate the same denominators for every analysis, including empty strata.
m4d_groups <- function(d) {
  g <- list()
  add <- function(level, region, country, ix) {
    list(Level=level, Region=region, Country=country, ix=ix)
  }
  g[[1]] <- add("Overall","All","All",seq_len(nrow(d)))
  for (region in sort(unique(d$Region))) {
    ir <- which(d$Region == region)
    g[[length(g)+1L]] <- add("Region",region,"All",ir)
    for (country in sort(unique(d$Country[ir]))) {
      g[[length(g)+1L]] <- add("Country",region,country,ir[d$Country[ir] == country])
    }
  }
  stopifnot(length(g)==58L)
  g
}

m4d_pct <- function(a,b) ifelse(b > 0, 100 * a / b, NA_real_)

m4d_agreement <- function(d, groups, weights=NULL) {
  x <- as.matrix(d[m4d_items])
  valid <- !is.na(x)
  yes <- valid & x >= 3
  if (!is.null(weights)) stopifnot(length(weights)==nrow(d), all(is.finite(weights)), all(weights > 0))
  strata <- expand.grid(AgeGroup=c("All",m4d_bands),Gender=c("All",m4d_genders),
                        stringsAsFactors=FALSE)
  out <- vector("list", length(groups)*nrow(strata))
  k <- 0L
  for (g in groups) for (i in seq_len(nrow(strata))) {
    a <- strata$AgeGroup[i]
    s <- strata$Gender[i]
    ix <- g$ix
    if (a!="All") ix <- ix[d$AgeGroup[ix]==a]
    if (s!="All") ix <- ix[d$Gender[ix]==s]
    y <- x[ix,,drop=FALSE]
    n <- colSums(valid[ix,,drop=FALSE])
    agree <- colSums(yes[ix,,drop=FALSE])
    z <- data.frame(Level=g$Level, Region=g$Region, Country=g$Country, AgeGroup=a, Gender=s,
                    Item=m4d_items, Eligible_n=length(ix), Valid_n=n, DK_n=length(ix)-n,
                    Strongly_disagree_n=colSums(y==1,na.rm=TRUE),
                    Somewhat_disagree_n=colSums(y==2,na.rm=TRUE),
                    Somewhat_agree_n=colSums(y==3,na.rm=TRUE),
                    Strongly_agree_n=colSums(y==4,na.rm=TRUE),
                    Agree_n=agree, Agree_pct=m4d_pct(agree,n),
                    Display=ifelse(n==0,"No valid answers",ifelse(n<30,"Small base","Shown")),
                    row.names=NULL)
    z$Strong_pct <- m4d_pct(z$Strongly_agree_n,n)
    if (!is.null(weights)) {
      wi <- weights[ix]
      z$Valid_weight <- colSums(valid[ix,,drop=FALSE] * wi)
      z$Agree_weight <- colSums(yes[ix,,drop=FALSE] * wi)
      z$Weighted_pct <- m4d_pct(z$Agree_weight,z$Valid_weight)
      z$Difference_pp <- z$Weighted_pct-z$Agree_pct
      z$Strong_weight <- colSums((y==4) * wi,na.rm=TRUE)
      z$Strong_weighted_pct <- m4d_pct(z$Strong_weight,z$Valid_weight)
      z$Strong_difference_pp <- z$Strong_weighted_pct-z$Strong_pct
      w2 <- colSums(valid[ix,,drop=FALSE] * wi^2)
      z$Kish_effective_n <- ifelse(w2>0,z$Valid_weight^2/w2,NA_real_)
    }
    k <- k+1L
    out[[k]] <- z
  }
  z <- do.call(rbind,out)
  rownames(z) <- NULL
  stopifnot(all(z$Agree_n==z$Strongly_agree_n+z$Somewhat_agree_n),
            all(z$Valid_n==z$Agree_n+z$Strongly_disagree_n+z$Somewhat_disagree_n),
            all(z$Valid_n+z$DK_n==z$Eligible_n), nrow(z)==length(groups)*nrow(strata)*6L)
  totals <- z[z$Level=="Overall" & z$AgeGroup=="All" & z$Gender=="All",]
  stopifnot(sum(totals$Valid_n)==193488, sum(totals$DK_n)==3234)
  for (level in c("Region","Country")) {
    for (age in c(TRUE,FALSE)) for (gender in c(TRUE,FALSE)) {
      s <- z[z$Level==level & (z$AgeGroup=="All")==age & (z$Gender=="All")==gender,]
      check <- aggregate(cbind(Valid_n,Agree_n)~Item,s,sum)
      ix <- match(totals$Item,check$Item)
      stopifnot(all(check$Valid_n[ix]==totals$Valid_n),all(check$Agree_n[ix]==totals$Agree_n))
    }
  }
  z
}
