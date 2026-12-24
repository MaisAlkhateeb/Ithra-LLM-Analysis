# Original responses stay intact in the two private extract layouts.
# Derived ratings and complete totals are private analysis inputs only.
source("R/common.R")
source("R/import.R")
x <- get_cache("source"); book <- get_cache("book"); d <- get_cache("selection")
stopifnot(identical(d$ID,x$UniqueID))
for (i in seq_along(items)) {
  raw <- x[[raw_items[i]]]
  # Verify the anchors for every item before any directional conversion.
  opts <- tolower(gsub("[^a-zA-Z ]","",decode(1:5,raw_items[i],book)))
  stopifnot(identical(opts,c("strongly agree","somewhat agree","somewhat disagree","strongly disagree","dont know")))
  d[[items[i]]] <- ifelse(raw %in% 1:4,5-raw,NA_real_)
}
d$Score <- rowMeans(d[items],na.rm=TRUE)
d$Score[!d$Eligible] <- NA_real_
stopifnot(all(d$Score[d$Eligible]>=1 & d$Score[d$Eligible]<=4))
# Six-item sum is only a completeness cross-check. Analyses use Score.
d$Total <- rowSums(d[items],na.rm=FALSE)
stopifnot(sum(!is.na(d$Total[d$Eligible]))==30075,
          all(d$Total[d$Complete] %in% 6:24), all(is.na(d$Total[d$Valid<6])))
put(d,"study")
# Flag logical tensions without deleting participants. Ever use and current frequency use different time windows.
d$Never <- d$Yes & x$Q2026_AISCREEN2 %in% 8
d$SourceNever <- d$Yes & x$Q2026_HEALTHSOURCE1r7 %in% 1 & x$Q2026_HEALTHSOURCE_2_3r3 %in% 5
d$PurposeNever <- d$Yes & x$Q2026_CC1r9 %in% 1 & x$Q2026_HEALTHSOURCE_2_3r3 %in% 5
d$HealthNo <- d$Screen %in% 2 & (x$Q2026_HEALTHSOURCE_2_3r3 %in% 1:4 | x$Q2026_HEALTHSOURCE1r7 %in% 1)
d$HealthUnresolved <- (d$Screen %in% 3 | is.na(d$Screen)) &
   (x$Q2026_HEALTHSOURCE_2_3r3 %in% 1:4 | x$Q2026_HEALTHSOURCE1r7 %in% 1)
d$Flag <- d$Never | d$SourceNever | d$PurposeNever
flags <- c("Never","SourceNever","PurposeNever","Flag","HealthNo","HealthUnresolved")
audit <- d[c("ID","Country","Screen","Eligible","Complete",flags)]
audit$Frequency <- x$Q2026_AISCREEN2
audit$AI_health_source <- x$Q2026_HEALTHSOURCE1r7
audit$AI_health_purpose <- x$Q2026_CC1r9
audit$AI_consultation <- x$Q2026_HEALTHSOURCE_2_3r3
write_out(audit[rowSums(audit[flags])>0,],"M4B/review_only.csv")
auditgroup <- function(a) data.frame(Rule=flags,All=colSums(a[flags]),
      Eligible=colSums(a[a$Eligible,flags]),Complete=colSums(a[a$Complete,flags]),Excluded_by_flag=0L)
write_out(rbind(data.frame(Country="All countries",auditgroup(d)),by_slice(d,"Country",auditgroup)),
          "M4B/consistency_counts.csv")
# Country-specific age categories can straddle our bands. Rebuild from age in years everywhere.
bands <- list(QAGECODE=c(0,18,25,55,65,Inf),QAGECODE_UAE_SA=c(0,18,25,35,45,55,Inf),QAGECODE_KU=c(0,18,30,40,Inf))
mappings <- lapply(names(bands),function(k) {
  cutpts <- bands[[k]]
  ix <- which(!is.na(x[[k]]))
  y <- d[ix,c("Country","Age","AgeGroup","Eligible")]
  y$Scheme <- k; y$Original <- x[[k]][ix]
  y$Provider_label <- decode(y$Original,k,book)
  y$Expected <- cut(y$Age,cutpts,labels=FALSE,right=FALSE)
  y$Crosses_cut <- vapply(y$Original,function(j) if(is.na(j)||j>=length(cutpts)) TRUE else
          any(age_breaks>cutpts[j] & age_breaks<cutpts[j+1]),logical(1))
  by_slice(y,c("Country","Scheme","Original","Provider_label","AgeGroup"),function(a)
     data.frame(N=nrow(a),Eligible=sum(a$Eligible),Age_min=min(a$Age),Age_max=max(a$Age),
                Boundary_conflict=any(a$Crosses_cut),Age_code_mismatches=sum(a$Expected!=a$Original)))
})
write_out(do.call(rbind,mappings),"M4B/age_crosswalk.csv")
write_out(by_slice(d,"Country",function(a) {
  n <- tabulate(match(a$AgeGroup,age_names),length(age_names))
  valid <- tabulate(match(a$AgeGroup[a$Eligible],age_names),length(age_names))
  data.frame(Band=age_names,Full_n=n,Full_pct=pct(n,nrow(a)),Eligible_n=valid,Eligible_pct=pct(valid,sum(a$Eligible)))
}),"M4B/age_by_country.csv")
# One populated source per residence, interpreted using its country-specific key.
rg <- grep("^QREGION_[A-Z]{2}$",names(x),value=TRUE)
regs <- as.matrix(x[rg]);stopifnot(all(rowSums(!is.na(regs))==1))
rr <- max.col(!is.na(regs),ties.method="first")
region_code <- regs[cbind(seq_len(nrow(x)),rr)]
region_label <- rep(NA_character_,nrow(x))
for(i in unique(rr)) region_label[rr==i] <- decode(region_code[rr==i],rg[i],book)
area_key <- unique(data.frame(Country=d$Country,Region=d$Region,Country_code=x$QCOUNTRY,Region_field=rg[rr]))
stopifnot(nrow(area_key)==50,!anyDuplicated(area_key$Country),!anyNA(region_label))
write_out(area_key,"M4B/countries.csv")
langs <- grep("^Q2026_CC10_Codedr[0-9]+$",names(x),value=TRUE)
lm <- as.matrix(x[langs]);stopifnot(all(lm %in% 0:1),all(rowSums(lm)>0))
langcodes <- as.integer(sub(".*r","",langs))
labl <- decode(langcodes,"Q2026_CC10_Coded",book)
collapse_lang <- function(values) {
  s <- rep("",nrow(x))
  for (j in seq_along(values)) {
    idx <- which(lm[,j]==1); old <- s[idx]
    if(length(idx)) s[idx] <- ifelse(nzchar(old),paste(old,values[j],sep=" | "),values[j])
  }
  s
}
codes <- labels <- setNames(vector("list",nrow(config)),config$Column)
for(j in seq_len(nrow(config))) {
  k <- config$Field[j]
  if(k=="QREGION_*"){
    codes[[j]] <- region_code; labels[[j]] <- region_label
  } else if(k=="Q2026_CC10_Coded"){
    codes[[j]] <- collapse_lang(langcodes); labels[[j]] <- collapse_lang(labl)
  } else {
    codes[[j]] <- x[[k]]; labels[[j]] <- decode(x[[k]],k,book)
  }
}
codes <- as.data.frame(codes,check.names=FALSE)
labels <- as.data.frame(labels,check.names=FALSE)
stopifnot(ncol(codes)==50,ncol(labels)==50,identical(is.na(codes),is.na(labels)),
          sum(rowSums(lm)>1)==1898,all(codes$Respondent_ID==d$ID))
put(codes,"codes");put(labels,"labels")
# The numeric CSV uses the original 100 flags, including unselected options, to avoid text or losing languages.
num <- cbind(codes[setdiff(names(codes),"Online_Languages")],x[langs])
stopifnot(all(vapply(num,is.numeric,logical(1))))
write_out(labels,"extracts/Ithra_Full_40002.csv")
write_out(labels[d$Eligible,],"extracts/Ithra_LLM_32787.csv")
write_out(num,"extracts/Ithra_Codes_40002.csv")
cfg <- config
cfg$Question <- unname(book$q[cfg$Field])
cfg$Question[cfg$Field=="QREGION_*"] <- "Residence region within the respondent’s country. See Countries for the source field."
cfg$Question[cfg$Field=="QINCOME_SUM"] <- "Provider household income band in USD."
cfg$Question[cfg$Field=="ONLINE_FRIEND_RATIO_SCORE"] <- "Provider online friend ratio on a 0–100 scale. Values are unchanged."
cfg$Question[cfg$Field=="Q2023OECDSATISFACTION"] <- paste(cfg$Question[cfg$Field=="Q2023OECDSATISFACTION"],"Keep 0–10 as recorded.")
cfg$Question[cfg$Field=="Q2026_CC10_Coded"] <- "Online languages. A vertical bar separates selections. The numeric CSV retains each binary indicator."
stopifnot(!anyNA(cfg$Question))
write_out(cfg,"M4B/columns.csv")
lv <- book$levels[book$levels$Field %in% c(cfg$Field,rg),]
write_out(lv,"M4B/value_labels.csv")
write_out(data.frame(Field=langs,Code=langcodes,Language=labl,Selected=colSums(lm)),"M4B/online_languages.csv")
write_out(data.frame(Column=names(labels),Full_nonblank=colSums(!is.na(labels)),
        Eligible_nonblank=colSums(!is.na(labels[d$Eligible,]))),"M4B/field_completeness.csv")
print(auditgroup(d))
