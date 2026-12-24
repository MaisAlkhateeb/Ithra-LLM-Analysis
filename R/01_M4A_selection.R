# Read original files, verify eligibility, audit country flow. Running this stage never imputes or fits a model.
source("R/common.R")
source("R/import.R")
prepare_A <- function(src) {
  x <- src$r
  book <- parse_book(src$key)
  stopifnot(nrow(x)==40002, !anyNA(x$UniqueID), !anyDuplicated(x$UniqueID),
            all(select_fields(names(x)) %in% names(x)))
  z <- as.matrix(x[raw_items])
  stopifnot(all(is.na(z) | z %in% 1:5),all(is.na(x$Q2023ET8_NEW)|x$Q2023ET8_NEW %in% 1:3))
  nvalid <- rowSums(z>=1 & z<=4,na.rm=TRUE)
  ndk <- rowSums(z==5,na.rm=TRUE)
  nb <- rowSums(is.na(z))
  yes <- x$Q2023ET8_NEW %in% 1
  age <- !is.na(x$QAGE) & x$QAGE>=18 & x$QAGE<=85
  eligible <- yes & age & nvalid>0
  cn <- decode(x$QCOUNTRY,"QCOUNTRY",book)
  area <- regions$Region[match(cn,regions$Country)]
  if(anyNA(area)) stop("Review country mapping: ",paste(unique(cn[is.na(area)]),collapse=", "))
  d <- data.frame(ID=x$UniqueID,Country=cn,Region=area,Age=x$QAGE,AgeGroup=ages(x$QAGE),
                  Gender=decode(x$QGENDER,"QGENDER",book),Education=decode(x$QEDUCATION,"QEDUCATION",book),
                  Screen=x$Q2023ET8_NEW,Yes=yes,AgeOK=age,Valid=nvalid,DK=ndk,Blank=nb,Eligible=eligible,
                  Complete=eligible & nvalid==6,SkipAI=is.na(x$Q2023ET8_NEW)& x$Q2026_AISCREEN1 %in% 4:5)
  d$Reason <- ifelse(is.na(d$Screen),"Screen blank",ifelse(d$Screen==2,"No",
              ifelse(d$Screen==3,"Screen DK",ifelse(!age,"Age outside 18-85 or absent",
              ifelse(ndk==6,"Six DK",ifelse(nvalid==0,"No valid response","Eligible"))))))
  d$UnexplainedScreen <- is.na(d$Screen)&!d$SkipAI
  d$RouteCheck <- (yes & nb>0) | (!yes & nb<6)
  flow <- function(a) data.frame(Start=nrow(a),Yes=sum(a$Yes),No=sum(a$Screen %in% 2),
         Screen_DK=sum(a$Screen %in% 3),Screen_blank=sum(is.na(a$Screen)),Inferred_skip=sum(a$SkipAI),
         Screen_blank_unexplained=sum(a$UnexplainedScreen),All_R_blank=sum(a$Blank==6),
         Route_exceptions=sum(a$RouteCheck),Age_excluded_yes=sum(a$Yes & !a$AgeOK),
         All_DK_after_age=sum(a$Yes & a$AgeOK & a$DK==6),
         Other_no_rating_after_age=sum(a$Yes&a$AgeOK&a$Valid==0&a$DK<6),
         Eligible=sum(a$Eligible),Complete=sum(a$Complete),Partial=sum(a$Eligible & !a$Complete),
         Lost=nrow(a)-sum(a$Eligible),Eligible_pct=pct(sum(a$Eligible),nrow(a)))
  f <- by_slice(d,c("Region","Country"),flow)
  f <- rbind(data.frame(Region="Overall",Country="All countries",flow(d)),f)
  stopifnot(with(f,all(Start==Yes+No+Screen_DK+Screen_blank & Yes==Age_excluded_yes+All_DK_after_age+
              Other_no_rating_after_age+Eligible & Eligible==Complete+Partial)))
  write_out(f,"M4A/eligibility_by_country.csv")
  write_out(f[f$Country %in% c("China","Australia","Germany"),],"M4A/three_countries.csv")
  write_out(data.frame(ID=d$ID,Country=d$Country,Screen=d$Screen,Age=d$Age,Valid=nvalid,DK=ndk,Blank=nb,
                       Eligible=eligible,Reason=d$Reason,Routing_exception=d$RouteCheck),"M4A/participant_flow.csv")
  write_out(as.data.frame(table(Familiarity=x$Q2026_AISCREEN1,Screen=x$Q2023ET8_NEW,useNA="ifany")),
            "M4A/familiarity_by_screen.csv")
  if(any(d$RouteCheck) || any(d$UnexplainedScreen)) stop("Unexpected routing. Inspect M4A before proceeding.")
  stopifnot(sum(yes)==33199, sum(yes & !age)==5,sum(eligible)==33102,sum(d$Complete)==30075,
            sum(ndk[eligible])==4343, sum(nvalid[eligible])==194269,all(nvalid+ndk+nb==6))
  put(data.frame(ID=x$UniqueID,Weight=x$allwt,x[c("QNATIONALITYCODE_KU","QNATIONALITYCODE_SA","QNATIONALITYCODE_UAE","QREGION_US_CODE","QREGION_CA")]),"weight")
  x$allwt <- NULL
  put(x,"source");put(book,"book");put(d,"selection")
  print(f[f$Country %in% c("All countries","China","Australia","Germany"),],row.names=FALSE)
  invisible(d)
}
source("R/stream.R")
if (Sys.getenv("ITHRA_READER","stream")=="readxl") prepare_A(input_books()) else prepare_A(input_books_stream())
