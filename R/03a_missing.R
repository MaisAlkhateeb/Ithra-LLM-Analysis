# M4C diagnostic pass. Read-only, no imputation.
source("R/common.R")
d <- study(full=TRUE); x <- get_cache("source")
stopifnot(identical(x$UniqueID,d$ID))
for(j in seq_along(items)) d[[items[j]]] <- x[[raw_items[j]]]
samples <- list(Full=rep(TRUE,nrow(d)),Prior_AI=d$Yes,Eligible=d$Eligible)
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
stopifnot(nrow(im)==3L*51L*6L,all(im$Valid+im$Blank+im$DK==im$N),sum(im$Unexplained_blank)==0L)
write_out(im,"M4C/item_missing_by_country.csv")
write_out(combine(map_dk,c("Prior_AI","Eligible")),"M4C/DK_thresholds.csv")
write_out(combine(map_c,names(samples)),"M4C/patterns.csv")
a <- d[d$Yes,]
summary <- data.frame(Measure=c("Meeting estimate","Any DK on R7 to R12","Meeting minus observed",
          "All six DK","One to five DK before age restriction","Age exclusions among prior users",
          "Six observed after age restriction","One to five DK retained","All eligible",
          "Eligible DK cells","Observed eligible ratings","All six blank outside user group"),
          Unit=c(rep("people",9),rep("ratings",2),"people"),
          Count=c(3190,sum(a$DK>0),3190-sum(a$DK>0),sum(a$DK==6),
            sum(a$DK %in% 1:5),sum(!a$AgeOK),sum(a$Complete),sum(a$Eligible & !a$Complete),
            sum(a$Eligible),sum(a$DK[a$Eligible]),sum(a$Valid[a$Eligible]),sum(!d$Yes & d$Blank==6)))
stopifnot(all(summary$Count==c(3190,3119,71,92,3027,5,30075,3027,33102,4343,194269,6803)))
write_out(summary,"M4C/reconciliation.csv")
write_out(by_slice(d[d$Eligible,],c("Gender","AgeGroup"),function(a) data.frame(N=nrow(a),Partial_n=sum(a$DK>0),
 Partial_pct=100*mean(a$DK>0),DK_cells=sum(a$DK),DK_cell_pct=100*sum(a$DK)/(6*nrow(a)))),"M4C/partial_by_gender_age.csv")
print(summary,row.names=FALSE)
