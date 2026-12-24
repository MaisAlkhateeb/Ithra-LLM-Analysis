# Provider workbooks are matched by sheet content, never by row position in a prior extract.
locate <- function(var,pattern) {
  p <- Sys.getenv(var)
  if(!nzchar(p)){
    paths <- list.files("input",pattern="\\.xlsx$",ignore.case=TRUE,full.names=TRUE)
    p <- paths[grepl(pattern,basename(paths),ignore.case=TRUE) & !startsWith(basename(paths),"~$")]
  }
  if(length(p)!=1L || !file.exists(p)) stop("Supply one workbook in input/ or set ",var," to its path.")
  p
}
select_fields <- function(h,book=NULL){
  spec <- c(setdiff(config$Field,c("QREGION_*","Q2026_CC10_Coded")),"QAGECODE","QAGECODE_UAE_SA","QAGECODE_KU",
            "Q2026_CC1r9","Q2026_HEALTHSOURCE1r7","Q2026_HEALTHSOURCE_2_3r3","allwt","QNATIONALITYCODE_KU","QNATIONALITYCODE_SA","QNATIONALITYCODE_UAE","QREGION_US_CODE")
  spec <- union(spec,c("QUCLALONELINESS_SCORE","Q2026SC1","Q2023ET7"))
  if(!is.null(book)) {
    dk <- with(book$levels,Field[tolower(gsub("[^a-zA-Z]","",Label))=="dontknow"])
    spec <- union(spec,intersect(h,dk))
  }
  if(!all(spec %in% h)) stop("Missing fields: ",paste(setdiff(spec,h),collapse=", "))
  reg <- grep("^QREGION_[A-Z]{2}$",h,value=TRUE)
  lang <- grep("^Q2026_CC10_Codedr[0-9]+$",h,value=TRUE)
  stopifnot(length(reg)==50,length(lang)==100,!anyDuplicated(spec))
  unique(c(spec,reg,lang))
}
input_books <- function(){
  need("readxl")
  data_path <- locate("ITHRA_DATA","Case Level Data|^Ithra_Original_Data|^cases.xlsx$")
  key_path <- locate("ITHRA_KEY","Code[ _]?Book|^answer.xlsx$")
  message("Reading ",basename(key_path))
  key <- as.data.frame(readxl::read_excel(key_path,sheet="Answer Key",range="B5:D3234",
       col_names=c("key","link","txt"),col_types="text",trim_ws=TRUE))[c("key","txt")]
  h <- names(readxl::read_excel(data_path,sheet="Data",n_max=0,.name_repair="minimal"))
  pick <- select_fields(h,parse_book(key))
  if(anyDuplicated(h[h %in% pick])) stop("Duplicate source headers.")
  message("Importing ",length(pick)," fields from ",basename(data_path),". Allow a few minutes for the large sheet.")
  r <- as.data.frame(readxl::read_excel(data_path,sheet="Data",col_types=ifelse(h %in% pick,"numeric","skip"),
               .name_repair="minimal"),check.names=FALSE)[pick]
  list(r=r,key=key)
}
parse_book <- function(key) {
  # Answer Key B is populated only when a new question starts. D contains its question and code labels.
  key$key[is.na(key$key)] <- ""; key$txt[is.na(key$txt)] <- ""
  start <- which(nzchar(trimws(key$key)))
  field <- trimws(key$key[start]); text <- trimws(key$txt[start])
  q <- setNames(text,field)
  group <- field[findInterval(seq_len(nrow(key)),start)]
  mask <- grepl('^[0-9]+[[:space:]]*=',trimws(key$txt)) & !nzchar(key$key)
  txt <- trimws(key$txt[mask])
  levels <- data.frame(Field=group[mask],Code=as.integer(sub('[[:space:]]*=.*','',txt)),
                       Label=sub('"$','',sub('^[0-9]+[[:space:]]*=[[:space:]]*"?','',txt)))
  list(q=q,levels=levels)
}
decode <- function(x,field,book){
  levels <- book$levels[book$levels$Field==field,,drop=FALSE]
  if(!nrow(levels)) return(x)
  if(anyDuplicated(levels$Code)) stop("Duplicate labels for ",field)
  lab <- levels$Label[match(x,levels$Code)]
  bad <- unique(x[is.na(lab) & !is.na(x)])
  if(length(bad)) stop("Undocumented category in ",field,": ",paste(bad,collapse=", "))
  lab
}
