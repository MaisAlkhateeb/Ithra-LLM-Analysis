# Paired four-of-six prevalence. Sourcing this file never reads respondent data
# or writes results. run_paired() is called by the stage entry point.
if (!exists("study", mode="function")) source("R/common.R")

# Freeze eligibility before filling any missing responses. An imputation can
# change the classification, but it must not change this comparison's sample.
paired_rows <- function(d, x=as.matrix(d[items])) {
  x <- as.matrix(x)
  stopifnot(all(c("Eligible","Age","Valid","Region","Country","Weight") %in% names(d)),
            nrow(x)==nrow(d), ncol(x)==6L, is.numeric(x))
  i <- which(d$Eligible & d$Age>=18 & d$Age<=84 & d$Valid>=4)
  z <- d[i, intersect(c("Region","Country","Gender","Age","Weight"),names(d)), drop=FALSE]
  x <- x[i,,drop=FALSE]
  stopifnot(nrow(z)>0, !anyNA(z), all(is.finite(z$Weight) & z$Weight>0),
            all(is.na(x) | x %in% 1:4), all(rowSums(!is.na(x))>=4))
  # R7-R12 have already been oriented in M4B. A DK supplies no endorsement.
  agreed <- rowSums(x >= 3, na.rm=TRUE)
  z$Agree <- agreed >= 4
  z$Strong <- rowSums(x == 4, na.rm=TRUE) >= 4
  # The continuous score is the mean of substantive ratings only.
  s <- rowMeans(x, na.rm=TRUE)
  z$Mean_gt_2 <- s > 2
  z$Mean_gt_2_5 <- s > 2.5
  z$Mean_ge_3 <- s >= 3
  z$All_six_agree <- agreed == 6
  z
}

# Empty strata have a zero denominator and undefined percentages. Use the
# complete list of countries for each age and gender slice.
paired_rates <- function(z, places, definitions=c("Agree","Strong")) {
  out <- places
  group <- match(z$Country, places$Country)
  stopifnot(!anyNA(group), !anyDuplicated(places$Country))
  out$N <- tabulate(group, nbins=nrow(places))
  total <- function(v) {
    ans <- numeric(nrow(places))
    if (length(v)) {
      sums <- rowsum(matrix(as.numeric(v),ncol=1L),group,reorder=FALSE)
      ans[as.integer(rownames(sums))] <- sums[,1]
    }
    ans
  }
  denom <- total(z$Weight)
  for (nm in definitions) {
    y <- z[[nm]]
    count <- total(y)
    unweighted <- pct(count,out$N)
    weighted <- pct(total(y*z$Weight),denom)
    out[[paste0(nm,"_n")]] <- count
    out[[paste0(nm,"_unweighted_pct")]] <- unweighted
    out[[paste0(nm,"_weighted_pct")]] <- weighted
    out[[paste0(nm,"_difference_pp")]] <- weighted - unweighted
  }
  out
}

paired_places <- function(z) {
  p <- unique(data.frame(Region=as.character(z$Region), Country=as.character(z$Country)))
  p <- p[order(p$Country),,drop=FALSE]
  rownames(p) <- NULL
  p
}

# Callable for observed or imputed ratings, in exactly the order of d.
paired_country <- function(d, x=as.matrix(d[items])) {
  z <- paired_rows(d, x)
  paired_rates(z, paired_places(z))
}

# Country percentages carry equal weight in regional and international
# estimates. N and event counts are descriptive support, not pooled estimators.
paired_levels <- function(countries) {
  countries$Level <- "Country"
  countries$Countries_present <- as.integer(countries$N > 0)
  countries$Countries_total <- 1L
  average <- function(z, region, level) {
    out <- z[1,,drop=FALSE]
    out$Region <- region
    out$Country <- "All"
    out$Level <- level
    present <- z$N > 0
    for (nm in c("N","Countries_present","Countries_total",grep("_n$",names(z),value=TRUE)))
      out[[nm]] <- sum(z[[nm]])
    for (nm in grep("_(pct|pp)$",names(z),value=TRUE))
      out[[nm]] <- if (any(present)) mean(z[[nm]][present]) else NA_real_
    out
  }
  areas <- lapply(split(countries,countries$Region),function(z) average(z,z$Region[1],"Region"))
  out <- rbind(countries,do.call(rbind,areas),average(countries,"All","Overall"))
  rownames(out) <- NULL
  out[c("Level","Region","Country","Countries_present","Countries_total",setdiff(names(countries),
      c("Level","Region","Country","Countries_present","Countries_total")))]
}

run_paired <- function() {
  d <- study(weights=TRUE)
  z <- paired_rows(d)
  places <- paired_places(z)
  country <- paired_rates(z,places)
  stopifnot(nrow(country)==50L, length(unique(country$Region))==7L,
            sum(country$N)==32787L, all(country$N>0),
            all(country$Strong_n<=country$Agree_n), all(country$Agree_n<=country$N))
  levels <- paired_levels(country)
  region <- levels[levels$Level=="Region",]
  overall <- levels[levels$Level=="Overall",]
  save_csv <- function(tab,name) write_out(tab,paste0("M4D/paired_",name,".csv"))
  save_csv(country,"country")
  save_csv(region,"region")
  save_csv(overall,"overall")

  # All-age gender contrasts, all-gender age contrasts and their intersections.
  z$AgeGroup <- ages(z$Age)
  stopifnot(!anyNA(z$AgeGroup), !is.null(z$Gender), !anyNA(z$Gender))
  strata <- expand.grid(AgeGroup=c("All",sort(unique(z$AgeGroup))),
                        Gender=c("All",sort(unique(as.character(z$Gender)))), stringsAsFactors=FALSE)
  stratified <- lapply(seq_len(nrow(strata)),function(j) {
    a <- strata$AgeGroup[j]
    g <- strata$Gender[j]
    keep <- (a=="All" | z$AgeGroup==a) & (g=="All" | z$Gender==g)
    sub <- paired_levels(paired_rates(z[keep,,drop=FALSE],places))
    stopifnot(sum(keep)==sub$N[sub$Level=="Overall"])
    data.frame(AgeGroup=a,Gender=g,sub)
  })
  save_csv(do.call(rbind,stratified),"by_age_gender")

  # Keep eligibility, the original survey weights and country averaging fixed.
  defs <- c(Agree="At least four agree",Strong="At least four strongly agree",
            Mean_gt_2="Mean > 2",Mean_gt_2_5="Mean > 2.5",Mean_ge_3="Mean >= 3",
            All_six_agree="All six agree")
  sensitivity <- lapply(names(defs),function(nm) {
    tab <- paired_rates(z,places,nm)
    names(tab) <- sub(paste0("^",nm,"_"),"Case_",names(tab))
    data.frame(Definition=unname(defs[nm]),paired_levels(tab))
  })
  save_csv(do.call(rbind,sensitivity),"definitions")
  source("R/04p_plot.R",local=TRUE)
  paired_heatmap(country,region,overall,outpath("M4D/paired_heatmap.pdf"))
  message("Four-of-six country comparisons saved to output/M4D/paired_*. Differences are weighted minus unweighted.")
  invisible(country)
}
