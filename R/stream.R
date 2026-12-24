# Base R importer for the original 2026 No Qual and Code Book exports.
# This deliberately narrow reader checks the two layouts and uses cell positions.
# It handles sparse numeric case rows and shared-string headers. It never executes
# hyperlinks, reads macros or requires Excel. For a re-saved layout, use readxl.
ithra_part <- function(path, member, cap=4000000L) {
  con <- unz(path, paste0("xl/",member), open="rb")
  on.exit(close(con))
  x <- readBin(con, "raw", cap)
  if (length(x)==cap) stop("Unexpected large XML part: ",member)
  text <- rawToChar(x)
  Encoding(text) <- "UTF-8"
  text
}
ithra_text <- function(x) {
  x <- gsub("\r\n","\n",x,fixed=TRUE)
  x <- gsub("&lt;","<",x,fixed=TRUE)
  x <- gsub("&gt;",">",x,fixed=TRUE)
  x <- gsub("&apos;","'",x,fixed=TRUE)
  x <- gsub("&quot;",'"',x,fixed=TRUE)
  x <- trimws(gsub("&amp;","&",x,fixed=TRUE))
  x[!nzchar(x)] <- NA_character_
  x
}
ithra_strings <- function(path) {
  x <- ithra_part(path,"sharedStrings.xml")
  v <- strsplit(x,"</si>",fixed=TRUE)[[1]]
  v <- v[-length(v)]
  # The original sheets use plain text. Strip tags before decoding entities.
  if (!length(v) || any(grepl("<r>",v,fixed=TRUE))) stop("Unexpected shared-string layout")
  ithra_text(gsub("<[^>]+>","",v,perl=TRUE))
}
ithra_captures <- function(x,pattern) {
  m <- gregexpr(pattern,x,perl=TRUE)
  vals <- regmatches(x,m)[[1]]
  if (!length(vals)) stop("Unexpected XML in the selected workbook")
  vals
}
ithra_key <- function(path) {
  if (!grepl('<sheet name="Answer Key"',ithra_part(path,"workbook.xml"),fixed=TRUE))
    stop("The codebook does not have the Answer Key sheet")
  s <- ithra_strings(path)
  txt <- ithra_part(path,"worksheets/sheet1.xml")
  if (!grepl('dimension ref="B2:D3234"',txt,fixed=TRUE)) stop("Unexpected Answer Key layout")
  # Field names in column B are the cached strings from HYPERLINK. The question
  # text in column D is a zero-based shared-string index. Preserve blank cells.
  b <- ithra_captures(txt,'<c r="B[0-9]+"[^>]* t="str"><f>[^<]*</f><v>[^<]*</v>')
  d <- ithra_captures(txt,'<c r="D[0-9]+"[^>]* t="s"><v>[0-9]+</v>')
  pos <- function(z) as.integer(sub('^<c r="[BD]([0-9]+)".*','\\1',z,perl=TRUE))-4L
  val <- function(z) sub('^.*<v>([^<]*)</v>$','\\1',z,perl=TRUE)
  d <- d[pos(d)>0L]
  stopifnot(identical(pos(d),seq_len(3230L)),all(pos(b) %in% pos(d)),!anyDuplicated(pos(b)))
  field <- rep(NA_character_,3230L)
  field[pos(b)] <- ithra_text(val(b))
  key <- data.frame(key=field,txt=s[1L+as.integer(val(d))],stringsAsFactors=FALSE)
  stopifnot(key$key[1]=="UniqueID")
  key
}
ithra_locations <- function(text,pattern) {
  x <- gregexpr(pattern,text,fixed=TRUE,useBytes=TRUE)[[1]]
  if (x[1L]<0L) integer() else as.integer(x)
}
ithra_numbers <- function(bytes,from,to) {
  # Vectorised extraction avoids slicing a megabyte-long XML string per cell.
  if (!length(from)) return(numeric(0))
  widths <- to-from+2L
  part <- bytes[sequence(widths,from)]
  part[cumsum(widths)] <- as.raw(32L)
  out <- scan(text=rawToChar(part),what=double(),quiet=TRUE)
  stopifnot(length(out)==length(from))
  out
}
ithra_cases <- function(path,chunk=2097152L,book=NULL) {
  if (!grepl('<sheet name="Data"',ithra_part(path,"workbook.xml"),fixed=TRUE))
    stop("Missing Data worksheet")
  ss <- ithra_strings(path)
  con <- unz(path,"xl/worksheets/sheet1.xml",open="rb")
  on.exit(close(con))
  tail <- raw(0)
  nr <- 40002L
  done <- 0L
  tick <- 5000L
  repeat {
    part <- readBin(con,"raw",chunk)
    if (!length(part)) break
    bin <- c(tail,part)
    xml <- rawToChar(bin)
    ends <- ithra_locations(xml,"</row>")
    if (!length(ends)) {
      if (length(bin)>chunk*2L) stop("Row longer than expected")
      tail <- bin
      next
    }
    last <- ends[length(ends)]+5L
    tail <- if (last==length(bin)) raw(0) else bin[(last+1L):length(bin)]
    first <- 1L
    if (done==0L) {
      header <- substr(xml,1L,ends[1])
      if (!grepl('dimension ref="A1:UT40003"',header,fixed=TRUE))
        stop("Expected the original 566-column Data worksheet")
      names_xml <- ithra_captures(header,'<c r="[A-Z]+1"[^>]* t="s"><v>[0-9]+</v>')
      h <- ss[1L+as.integer(sub('^.*<v>([0-9]+)</v>$','\\1',names_xml,perl=TRUE))]
      stopifnot(length(h)==566L,h[1]=="UniqueID",!anyNA(h),!anyDuplicated(h))
      pick <- select_fields(h,book)
      # Map 1-based Excel column numbers to the requested order.
      keep <- match(h,pick,nomatch=0L)
      result <- matrix(NA_real_,nr,length(pick),dimnames=list(NULL,pick))
      first <- ends[1]+6L
    }
    block <- substr(xml,first,last)
    raw_block <- bin[first:last]
    rows <- ithra_locations(block,'<row r="')
    stopifnot(length(rows)>0L,done+length(rows)<=nr)
    sheet_rows <- done+seq_along(rows)+1L
    row_width <- nchar(as.character(sheet_rows))
    refs <- ithra_numbers(raw_block,rows+8L,rows+7L+row_width)
    stopifnot(all(as.integer(refs)==sheet_rows))
    # Positions refer to the original ASCII XML bytes. There are no self-closing
    # cells in this export, and unrecorded responses have no cell element.
    lt <- which(raw_block==as.raw(60L))
    tag <- as.integer(raw_block[lt+1L])
    cc <- lt[tag==99L]+6L  # <c
    vi <- which(tag==118L) # <v>
    vs <- lt[vi]+3L
    ve <- lt[vi+1L]-1L
    stopifnot(length(cc)==length(vs),length(vs)==length(ve),all(ve>=vs))
    left <- as.integer(raw_block[cc])-64L
    right <- as.integer(raw_block[cc+1L])-64L
    two <- right>0L
    col <- left
    col[two] <- 26L*left[two]+right[two]
    stopifnot(all(col>=1L & col<=length(h)))
    dst <- keep[col]
    take <- which(dst>0L)
    row <- findInterval(cc[take],rows)
    # Reject tagged text or formulas in any requested numeric case column.
    if (!all(vs[take]-cc[take]==6L+two[take]+row_width[row]))
      stop("A selected cell has an unexpected type. Use readxl for changed workbooks.")
    from <- vs[take]
    to <- ve[take]
    value <- as.numeric(as.integer(raw_block[from])-48L)
    long <- from!=to
    if (any(long)) value[long] <- ithra_numbers(raw_block,from[long],to[long])
    idx <- done+row+(dst[take]-1L)*nr
    stopifnot(all(is.finite(value)),!anyDuplicated(idx))
    result[idx] <- value
    done <- done+length(rows)
    if (done>=tick) {
      message("Read ",done," of ",nr," case rows")
      tick <- tick+5000L
    }
  }
  stopifnot(done==nr,!anyNA(result[,"UniqueID"]),!anyDuplicated(result[,"UniqueID"]))
  as.data.frame(result,check.names=FALSE)
}
input_books_stream <- function() {
  data_path <- locate("ITHRA_DATA","Case Level Data|^Ithra_Original_Data|^cases.xlsx$")
  key_path <- locate("ITHRA_KEY","Code[ _]?Book|^answer.xlsx$")
  message("Reading original XLSX workbooks with base R")
  key <- ithra_key(key_path)
  r <- ithra_cases(data_path,book=parse_book(key))
  list(r=r,key=key)
}
