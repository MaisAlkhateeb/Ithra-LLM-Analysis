# Read only the three prepared inputs. Export a short-lived, ID-free working
# file to the private temporary directory supplied by the Python driver.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args)==2L)
options(digits=16L, scipen=99)
Sys.umask("0077")
read <- function(name) readRDS(file.path(args[1], "_cache", "fy27", paste0(name,".rds")))
d <- read("study")
r <- read("source")
w <- read("weight")
fields <- paste0("Q2026_LLMDEPENDr",7:12)
z <- as.matrix(r[fields])
n <- rowSums(!is.na(z) & z>=1 & z<=4)
elig <- r$QAGE %in% 18:84 & r$Q2023ET8_NEW %in% 1 & n>=4
a <- as.matrix(d[elig,paste0("R",7:12)])
s <- z[elig,,drop=FALSE]
stopifnot(nrow(r)==40002L,!anyNA(r$UniqueID),!anyDuplicated(r$UniqueID),
          identical(d$ID,r$UniqueID),identical(d$ID,w$ID),all(d$Eligible==elig),
          sum(elig)==32787L,sum(n[elig]==6)==30075L,
          sum(!is.na(a))==193488L,all(is.na(a)==(s==5)),all(a[!is.na(a)]==5-s[!is.na(a)]),
          all(is.finite(w$Weight)),all(w$Weight>0),!anyNA(d$Country),!anyNA(d$Region))
map <- unique(data.frame(Country_code=r$QCOUNTRY,Country=d$Country,Region=d$Region))
stopifnot(nrow(map)==50L,!anyDuplicated(map$Country_code),!anyDuplicated(map$Country),
          length(unique(map$Region))==7L)
cols <- c("QAGE","QGENDER","QEDUCATION","Q2023ET8_NEW","QCOUNTRY",fields)
x <- as.data.frame(r[cols])
x$allwt <- w$Weight
# The numeric running index lets the analysis verify its row count.
x$UniqueID <- seq_len(nrow(x))
write.csv(x,file.path(args[2],"private.csv"),row.names=FALSE,na="",fileEncoding="UTF-8")
write.csv(map,file.path(args[2],"countries.csv"),row.names=FALSE,fileEncoding="UTF-8")
