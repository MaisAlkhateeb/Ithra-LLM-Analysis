# M4C diagnostic pass. Read-only, no imputation.
source("R/common.R")
source("R/03c_aux.R")
d <- study(full=TRUE); x <- get_cache("source")
stopifnot(identical(x$UniqueID,d$ID))
for(j in seq_along(items)) d[[items[j]]] <- x[[raw_items[j]]]
samples <- list(Full=rep(TRUE,nrow(d)),Prior_AI=d$Yes,AI_18_84=d$Yes & d$AgeOK,Eligible=d$Eligible)
map_items <- function(a){
  z <- as.matrix(a[items])
  blanks <- colSums(is.na(z))
  dk <- colSums(z==5,na.rm=TRUE)
  n <- nrow(z)
  data.frame(Item=items,N=n,Valid=n-blanks-dk,Blank=blanks,Blank_pct=pct(blanks,n),DK=dk,DK_pct=pct(dk,n),
    Inferred_skip=colSums(is.na(z)& !a$Yes),Unexplained_blank=colSums(is.na(z)&a$Yes),row.names=NULL)
}
map_dk <- function(a) {
  k <- 0:6; z <- a$DK
  any_n <- vapply(k,function(v)sum(z>=v),numeric(1))
  p <- vapply(k,function(v) sum(z>=v & z<=5),numeric(1))
  data.frame(DK_items=k,N=length(z),Exactly=tabulate(z+1,7),At_least=any_n,At_least_pct=pct(any_n,length(z)),
             At_least_but_max_5=ifelse(k==6,NA_integer_,p))
}
map_c <- function(a) {
  z <- as.matrix(a[items])
  bits <- ifelse(is.na(z),"B",ifelse(z==5,"D","V"))
  tab <- table(do.call(paste0,as.data.frame(bits)))
  data.frame(Sequence_R7_to_R12=names(tab),N=as.integer(tab),Pct=100*as.integer(tab)/sum(tab))
}
combine <- function(fun,sample_names) {
  do.call(rbind,lapply(sample_names,function(nm){
    a <- d[samples[[nm]],]
    aggregate <- data.frame(Region="Overall",Country="All countries",fun(a))
    cbind(Sample=nm,rbind(aggregate,by_slice(a,c("Region","Country"),fun)))
  }))
}
im <- combine(map_items,names(samples))
stopifnot(nrow(im)==length(samples)*51L*6L,all(im$Valid+im$Blank+im$DK==im$N),sum(im$Unexplained_blank)==0L)
write_out(im,"M4C/item_missing_by_country.csv")
write_out(combine(map_dk,c("Prior_AI","AI_18_84","Eligible")),"M4C/DK_thresholds.csv")
write_out(combine(map_c,names(samples)),"M4C/patterns.csv")
# The DK audit includes all AI users in the age range, including the 92
# people reporting six DK. Restricting first would censor the outcome.
a <- d[samples$AI_18_84,]
e <- a[a$Eligible,]
counts <- c("Meeting estimate"=3190,"Any DK before age restriction"=sum(d$Yes & d$DK>0),
   "Meeting minus observed"=3190-sum(d$Yes & d$DK>0),
   "One to five DK before age restriction"=sum(d$Yes & d$DK %in% 1:5),
   "Age exclusions among prior users"=sum(d$Yes & !d$AgeOK),
   "Prior users aged 18 to 84"=nrow(a),"Any DK aged 18 to 84"=sum(a$DK>0),
   "Six DK"=sum(a$DK==6),"Three to five DK"=sum(a$DK %in% 3:5),
   "Six observed after age restriction"=sum(a$Complete),
   "One to two DK retained"=sum(e$DK>0),"All eligible"=nrow(e),
   "All six blank outside user group before age restriction"=sum(!d$Yes & d$Blank==6),
   "Eligible DK cells"=sum(e$DK),"Observed eligible ratings"=sum(e$Valid))
stopifnot(all(counts==c(3190,3119,71,3027,6,33193,3118,92,314,30075,2712,32787,6803,3234,193488)))
audit <- data.frame(Measure=names(counts),Unit=c(rep("people",13),rep("ratings",2)),Count=unname(counts))
write_out(audit,"M4C/reconciliation.csv")
write_out(by_slice(e,c("Gender","AgeGroup"),function(a) data.frame(N=nrow(a),Partial_n=sum(a$DK>0),
 Partial_pct=100*mean(a$DK>0),DK_cells=sum(a$DK),DK_cell_pct=100*sum(a$DK)/(6*nrow(a)))),"M4C/partial_by_gender_age.csv")

# Compare minimum numbers of substantive ratings. No threshold for
# agreement is used to select people in this table.
ratings <- as.matrix(a[items])
ratings[ratings==5] <- NA_real_
scores <- rowMeans(5-ratings,na.rm=TRUE)
write_out(do.call(rbind,lapply(1:6,function(k){
  use <- a$Valid>=k
  data.frame(Minimum_answered=k,Primary=k==4,Users=nrow(a),Included=sum(use),
             Included_pct=pct(sum(use),nrow(a)),Excluded=sum(!use),
             Mean=mean(scores[use]),SD=sd(scores[use]),Median=median(scores[use]))
})), "M4C/minimum_answers.csv")

write_out(dk_masking(5-ratings),"M4C/masking_check.csv")
aux <- dk_aux(a,x)
write_out(aux$fields,"M4C/DK_reference_fields.csv")
a <- cbind(a,aux$data)
a$EdCode <- x$QEDUCATION[match(a$ID,x$UniqueID)]
a$Refusal_count <- a$Income_declined+a$Religion_declined
a$AnyDK <- a$DK>0
refusal <- function(g) {
  r <- g$Refusal_count>0
  k <- g$AnyDK
  n <- nrow(g)
  out <- data.frame(N=n,Any_DK_n=sum(k),Income_declined_n=sum(g$Income_declined),
    Religion_declined_n=sum(g$Religion_declined),Both_declined_n=sum(g$Refusal_count==2),
    Either_declined_n=sum(r),Any_DK_and_either_declined_n=sum(k & r))
  for (nm in names(out)[-1]) out[[sub("_n$","_pct",nm)]] <- pct(out[[nm]],n)
  out$Any_DK_among_declined_pct <- pct(sum(k & r),sum(r))
  out$Any_DK_among_disclosed_pct <- pct(sum(k & !r),sum(!r))
  out$Difference_pp <- out$Any_DK_among_declined_pct - out$Any_DK_among_disclosed_pct
  out
}
rr <- by_slice(a,c("Region","Country"),refusal)
overall <- refusal(a)
stopifnot(sum(rr$N)==nrow(a),overall$Either_declined_n==3062,overall$Any_DK_and_either_declined_n==563,
          sum(rr$Difference_pp>0,na.rm=TRUE)==44)
write_out(rbind(data.frame(Region="Overall",Country="All countries",overall),rr),
          "M4C/DK_refusal_by_country.csv")

# Restricting to fields recorded for every AI user is an exposure check.
# Similar patterns cannot establish a motive, direction of causation or MAR.
dk_stats <- function(g) {
  n <- nrow(g); y <- sum(g$AnyDK); p <- y/n; z <- qnorm(.975)
  center <- (p + z^2/(2*n))/(1+z^2/n)
  half <- z*sqrt((p*(1-p)+z^2/(4*n))/n)/(1+z^2/n)
  data.frame(N=n,Any_DK_n=y,Any_DK_pct=100*p,Wilson_low=100*(center-half),Wilson_high=100*(center+half))
}
group_stats <- function(basis,group) {
  row <- data.frame(Group=group,AnyDK=a$AnyDK)
  cbind(Basis=basis,by_slice(row,"Group",dk_stats))
}
habit <- function(v,basis) {
  groups <- cut(v,breaks=c(-1,0,1,2,5,10,20,Inf),labels=c("0","1","2","3-5","6-10","11-20","21+"))
  out <- rbind(group_stats(basis,as.character(groups)),group_stats(basis,ifelse(v>0,"Any","None")))
  out[order(match(out$Group,c(levels(groups),"None","Any"))),]
}
write_out(rbind(habit(a$Elsewhere,"All other DK fields"),
                habit(a$Common_DK,"Other DK fields recorded for everyone"),
                group_stats("Income or religion declined",ifelse(a$Refusal_count>0,"Yes","No")),
                group_stats("Number declined",as.character(a$Refusal_count))),
          "M4C/DK_elsewhere.csv")
write_out(dk_models(a),"M4C/DK_models.csv")
print(audit,row.names=FALSE)
