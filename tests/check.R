# Cross-check original values, eligibility, observed responses and the two Excel containers.
source("R/common.R")
local({
  x <- get_cache("source")
  d <- study(full=TRUE)
  eligible <- d$Eligible
  raw <- as.matrix(x[raw_items])
  nvalid <- rowSums(raw>=1 & raw<=4,na.rm=TRUE)
  dk <- rowSums(raw==5,na.rm=TRUE)
  inc <- x$Q2023ET8_NEW %in% 1 & x$QAGE %in% 18:84 & nvalid>=4L
  stopifnot(!anyDuplicated(d$ID),all(d$ID==x$UniqueID),nrow(d)==40002,
            all(inc==eligible),sum(inc)==32787,length(unique(d$Country[inc]))==50,
            length(unique(d$Region[inc]))==7,sum(dk>0)==3119,sum(dk==6)==92,
            sum(inc & dk>0)==2712,sum(inc & nvalid==6)==30075,
            sum(inc & d$Age==85)==0,sum(dk[inc])==3234,sum(nvalid[inc])==193488,
            all((rowSums(is.na(raw))==6)==!d$Yes),sum(!d$Yes)==6803)
  for(j in seq_along(items)) {
    good <- raw[,j] %in% 1:4
    obs <- d[[items[j]]]
    stopifnot(all(is.na(obs)==!good), all(obs[good]+raw[good,j]==5))
  }
  valid <- inc & nvalid==6
  stopifnot(all(d$Total[valid]==30-rowSums(raw[valid,])),all(is.na(d$Total[inc & !valid])))
  stopifnot(max(abs(d$Score[inc]-rowMeans(d[inc,items],na.rm=TRUE))) < 1e-12)
  fields <- names(get_cache("labels"))
  stopifnot(identical(fields,config$Column),length(fields)==50,!any(grepl("weight|score",fields,ignore.case=TRUE)))
  for (n in c("Full_40002","LLM_32787","Codes_40002")) {
    stem <- outpath(paste0("extracts/Ithra_",n))
    k <- if(n=="LLM_32787")32787L else 40002L
    stopifnot(file.exists(paste0(stem,".csv")))
    hdr <- names(read.csv(paste0(stem,".csv"),nrows=0L,check.names=FALSE))
    if (n=="Codes_40002") stopifnot(length(hdr)==149L) else {
      stopifnot(identical(hdr,fields))
      paths <- unzip(paste0(stem,".xlsx"),list=TRUE)$Name
      stopifnot(all(paste0("xl/worksheets/sheet",1:8,".xml") %in% paths))
    }
    id <- read.csv(paste0(stem,".csv"),colClasses=c("numeric",rep("NULL",length(hdr)-1L)),fileEncoding="UTF-8")[[1]]
    stopifnot(length(id)==k,identical(as.numeric(id),as.numeric(if(k==32787L)d$ID[inc] else d$ID)))
  }
  miss <- csv_in(outpath("M4C/item_missing_by_country.csv"))
  stopifnot(all(miss$Valid+miss$Blank+miss$DK==miss$N))
  message("PASS. Respondents, source codes, age, DK, totals, routing, IDs and extracts reconcile.")
})
