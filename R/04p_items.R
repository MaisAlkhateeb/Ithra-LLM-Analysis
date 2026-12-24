# A respondent contributes once to each item they rated. No person is
# classified by the number of endorsed items in Model 1.
item_pairs <- function(d, places=paired_places(d), strata=TRUE) {
  stopifnot(!anyDuplicated(d$ID), all(d$Yes & d$AgeOK), !anyNA(d$AgeGroup),
            all(is.finite(d$Weight) & d$Weight>0), !anyNA(d$Gender))
  cells <- if (strata) expand.grid(AgeGroup=c("All",sort(unique(d$AgeGroup))),
                                   Gender=c("All",sort(unique(d$Gender)))) else
    data.frame(AgeGroup="All",Gender="All")
  do.call(rbind,lapply(seq_len(nrow(cells)),function(i) {
    a <- as.character(cells$AgeGroup[i])
    g <- as.character(cells$Gender[i])
    ix <- (a=="All" | d$AgeGroup==a) & (g=="All" | d$Gender==g)
    z <- d[ix,c("Country","Weight",items),drop=FALSE]
    base <- tabulate(match(z$Country,places$Country),nbins=nrow(places))
    do.call(rbind,lapply(items,function(nm) {
      use <- !is.na(z[[nm]])
      v <- z[use,c("Country","Weight"),drop=FALSE]
      v$Agree <- z[[nm]][use]>=3
      v$Strong <- z[[nm]][use]==4
      rates <- paired_rates(v,places)
      rates$Cohort_n <- base
      rates$DK_n <- base-rates$N
      out <- paired_levels(rates)
      stopifnot(all(out$Strong_n<=out$Agree_n & out$Agree_n<=out$N),
                sum(use)==out$N[out$Level=="Overall"])
      data.frame(AgeGroup=a, Gender=g, Item=nm, out)
    }))
  }))
}

# Preserve the continuous measure. Each person's mean gives equal importance
# to their answered items. Countries enter the international mean equally.
mean_scores <- function(d) {
  z <- by_slice(d,c("Region","Country"),function(s)
    data.frame(N=nrow(s),Unweighted=mean(s$Score),Weighted=weighted.mean(s$Score,s$Weight)))
  avg <- function(s,region) data.frame(Region=region,Country="All",N=sum(s$N),
                            Unweighted=mean(s$Unweighted),Weighted=mean(s$Weighted))
  reg <- do.call(rbind,lapply(split(z,z$Region),function(s) avg(s,s$Region[1])))
  out <- rbind(data.frame(Level="Country",z),data.frame(Level="Region",reg),
               data.frame(Level="Overall",avg(z,"All")))
  out$Difference_points <- out$Weighted-out$Unweighted
  out
}
