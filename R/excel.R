# Stream Excel rows in small batches. This avoids building a 4-million-cell object in memory.
# Values are stored as literal text or numbers. No Excel formulas or executable content.
xl_ref <- function(n) ifelse(n<=26,LETTERS[n],paste0(LETTERS[(n-1)%/%26],LETTERS[1+(n-1)%%26]))
esc <- function(s){
  s <- enc2utf8(as.character(s))
  s <- gsub("&","&amp;",s,fixed=TRUE)
  s <- gsub("<","&lt;",s,fixed=TRUE)
  s <- gsub(">","&gt;",s,fixed=TRUE)
  gsub("[[:cntrl:]]"," ",s)
}
xpro <- '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
xns <- 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'
rns <- 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
pns <- 'http://schemas.openxmlformats.org/package/2006/relationships'
xmlfile <- function(path,body) writeLines(enc2utf8(paste0(xpro,body,collapse="")),path,useBytes=TRUE)
cellText <- function(address,s,style) paste0('<c r="',address,'" s="',style,'" t="inlineStr"><is><t>',esc(s),'</t></is></c>')
style_xml <- function() {
  fill <- c("173653","126C70","435879","774760","2A6552","534A79","7B5933",
            "E6EFF4","F9DFEC","FFFFFF","F1F6F9","FDF0F6","E2F1EF","D9E7F0")
  ft <- function(col,bold,size) paste0('<font>',if(bold)'<b/>' else '', '<sz val="',size,'"/><color rgb="FF',col,'"/><name val="Arial"/></font>')
  bg <- paste0('<fill><patternFill patternType="solid"><fgColor rgb="FF',fill,'"/><bgColor indexed="64"/></patternFill></fill>',collapse="")
  xf <- function(fi,fo=0,align="left",wrap=1)paste0('<xf numFmtId="0" fontId="',fo,'" fillId="',fi,
       '" borderId="0" xfId="0" applyFont="1" applyFill="1" applyAlignment="1"><alignment horizontal="',align,
       '" vertical="center" wrapText="',wrap,'"/></xf>')
  st <- c(xf(0),vapply(2:8,xf,character(1),fo=1,align="center"),xf(9,2,"center"),xf(10,2,"center"),
    xf(11),xf(12),xf(13),xf(14,2),xf(15,2),xf(2,1),xf(11,0,"center"),xf(12,0,"center"),
    xf(10,0,"center"),xf(14,0,"center"),xf(9,2),xf(2,3))
  paste0('<styleSheet xmlns="',xns,'"><fonts count="4">',ft("213949",FALSE,10),ft("FFFFFF",TRUE,10),ft("153856",TRUE,10),ft("FFFFFF",TRUE,13),
       '</fonts><fills count="16"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>',
       bg,'</fills><borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>',
       '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>',
       '<cellXfs count="',length(st),'">',paste(st,collapse=""),'</cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>')
}
sheetXML <- function(fn,tbl,widths,tab="225079",wide=FALSE,height=24,freeze=1L){
  nc <- ncol(tbl); nr <- nrow(tbl); hdr <- if(wide) 3L else 1L
  x <- xl_ref(seq_len(nc))
  stopifnot(length(widths)==nc, all(!is.na(x)),nr>0,freeze<nc)
  last <- paste0(x[nc],nr+hdr)
  out <- file(fn,open="wb")
  on.exit(close(out))
  emit <- function(s) writeLines(enc2utf8(s),out,useBytes=TRUE)
  emit(paste0(xpro,'<worksheet xmlns="',xns,'"><sheetPr><tabColor rgb="FF',tab,
    '"/></sheetPr><dimension ref="A1:',last,'"/><sheetViews><sheetView workbookViewId="0" showGridLines="0" zoomScale="85">',
    '<pane xSplit="',freeze,'" ySplit="',hdr,'" topLeftCell="',x[freeze+1],hdr+1,
    '" activePane="bottomRight" state="frozen"/></sheetView></sheetViews><sheetFormatPr defaultRowHeight="18"/><cols>'))
  emit(paste0('<col min="',seq_len(nc),'" max="',seq_len(nc),'" width="',widths,'" customWidth="1"/>'))
  emit("</cols><sheetData>")
  merges <- character()
  header <- function(val,at,ht,styles,merge=FALSE) {
    whichcol <- seq_len(nc)
    if(merge){
      r <- rle(val); end <- cumsum(r$lengths); start <- end-r$lengths+1L
      keep <- end>start
      if(any(keep)) merges <<- c(merges,paste0(x[start[keep]],at,":",x[end[keep]],at))
      whichcol <- start
    }
    emit(paste0('<row r="',at,'" ht="',ht,'" customHeight="1">',
       paste(cellText(paste0(x[whichcol],at),val[whichcol],rep_len(styles,nc)[whichcol]),collapse=""),'</row>'))
  }
  if(wide){
    grp <- config$Group;grp[1] <- "Participant"
    grp[18:23] <- "Relational LLM dependency"
    grp[15:17] <- "AI familiarity, adoption and frequency"
    header(grp,1,27,match(grp,unique(grp)),TRUE)
    header(config$Construct,2,42,ifelse(seq_len(nc) %in% c(11,14),9,8),TRUE)
    header(names(tbl),3,40,ifelse(seq_len(nc) %in% c(11,14),4,1))
  } else header(names(tbl),1,34,1)
  # Pre-escape each distinct value once per column. No conversion of textual categories to numbers.
  plains <- vapply(tbl,is.numeric,logical(1))
  endtags <- lapply(tbl,function(a) {
    vals <- unique(a)
    q <- if(is.numeric(a)) paste0('"><v>',as.character(vals),'</v></c>') else
      paste0('" t="inlineStr"><is><t>',esc(vals),'</t></is></c>')
    q[is.na(vals)] <- NA_character_
    q[match(a,vals)]
  })
  fixed <- paste0('<c r="',x)
  for(first in seq(1L,nr,by=1500L)){
    idx <- first:min(nr,first+1499L)
    rn <- idx+hdr
    body <- vector("list",nc)
    for(j in seq_len(nc)){
      style <- if(wide && j %in% c(11,14)) 12 else if(wide && j==1) 13 else
        if(wide && j %in% 18:23) ifelse(idx%%2==1,16,19) else
        if(!wide && j==1) 20 else if(plains[j]) 16+(idx+1L)%%2L else 10+(idx+1L)%%2L
      suffix <- endtags[[j]][idx]
      piece <- paste0(fixed[j],rn,'" s="',style,suffix)
      piece[is.na(suffix)] <- ""
      body[[j]] <- piece
    }
    rows <- do.call(paste0,body)
    emit(paste0('<row r="',rn,'" ht="',height,'" customHeight="1">',rows,'</row>'))
  }
  emit(paste0('</sheetData><autoFilter ref="A',hdr,':',last,'"/>'))
  if(length(merges)) emit(paste0('<mergeCells count="',length(merges),'">',
     paste0('<mergeCell ref="',merges,'"/>',collapse=""),'</mergeCells>'))
  emit('<pageMargins left="0.3" right="0.3" top="0.5" bottom="0.5" header="0.2" footer="0.2"/></worksheet>')
}
zip_excel <- function(root,path) {
  dest <- file.path(normalizePath(dirname(path)),basename(path))
  files <- c("[Content_Types].xml","_rels/.rels","xl/workbook.xml","xl/styles.xml","xl/_rels/workbook.xml.rels",
             paste0("xl/worksheets/sheet",seq_len(8L),".xml"))
  stopifnot(all(file.exists(file.path(root,files))))
  z <- tempfile(tmpdir=dirname(dest),fileext=".xlsx")
  if(requireNamespace("zip",quietly=TRUE)){
    zip::zipr(zipfile=z,files=files,root=root,include_directories=FALSE,mode="mirror")
  } else {
    if(!nzchar(Sys.which("zip"))) stop("Install the R package zip or the system zip command.")
    before <- setwd(root);on.exit(setwd(before),add=TRUE)
    st <- utils::zip(z,files,flags="-q -X")
    setwd(before);stopifnot(st==0)
  }
  check <- unzip(z,list=TRUE)$Name
  stopifnot(setequal(check,files))
  if(!file.copy(z,dest,overwrite=TRUE)) stop("Close the destination in Excel before replacing it.")
  unlink(z)
  invisible(dest)
}
make_excel <- function(valid,pack=zip_excel,root=tempfile("ithra_excel_")){
  sheet <- c("Labels","Codes","Guide","Columns","Response key","Countries","Selection","Languages")
  dest <- excel_container(root,sheet)
  on.exit(if(identical(pack,zip_excel)) unlink(root,recursive=TRUE))
  idx <- if(valid) which(get_cache("selection")$Eligible) else seq_len(40002)
  stopifnot(length(idx)==if(valid)32787 else 40002)
  widths <- pmin(40,pmax(20,nchar(config$Column)+4))
  widths[c(1,4,5,9,11,13,14,18:23)] <- c(21,52,47,42,37,30,39,rep(37,6))
  for(i in 1:2){
    name <- c("labels","codes")[i]
    message("Writing ",length(idx)," rows of ",name)
    tbl <- get_cache(name)[idx,,drop=FALSE]
    sheetXML(dest(i),tbl,widths,if(i==1)"116E71" else "274A67",TRUE,if(i==1)46 else 24)
  }
  guide <- data.frame(Topic=c("Sample","Eligibility","Partial responses","Labels","Codes","Pink columns",
        "Response key","Score policy","Online friend ratio","Age and geography","Blank cells","Survey source"),
    Explanation=c(if(valid) "32,787 eligible prior AI users across 50 countries." else "All 40,002 survey respondents across 50 countries.",
      "Prior AI use = Yes, age 18–84 inclusive and at least four valid responses to R7–R12. Consistency flags do not remove anyone.",
      "30,075 complete and 2,712 partial cases are eligible. The 92 people with six DK responses are in the full survey only.",
      "Rows 1–3 show groups, constructs and column names. Data start on row 4. Both tabs use the same respondent IDs and order.",
      "Recorded values, including DK. On R7–R12, 1 means strongly agree, 4 strongly disagree and 5 don’t know. No imputed values.",
      "Residence uses one country-specific field. Online languages keep every coded selection separated by a vertical bar.",
      "Match each column to its source field on Columns. For residence, find the country-specific field on Countries first.",
      "No survey weights, weighted values or scale totals. Scoring for analysis takes place in a separate R object.",
      "The requested ratio comes from Ithra and ranges from 0 to 100. Its original values are unchanged.",
      "Age is in years. Residence is within a country. The nine study regions are listed on Countries.",
      "The 6,803 respondents outside the prior-use group have six blank ratings. Explicit DK remains a separate response.",
      "Ithra Digital Wellbeing Global Research 2026, Data and Answer Key. Selection shows the full flow for both extracts."))
  sheetXML(dest(3),guide,c(29,96),"147977",height=42)
  read_tab <- function(s) csv_in(outpath(s))
  sheetXML(dest(4),read_tab("M4B/columns.csv"),c(32,33,45,35,78),"53648A",height=84)
  sheetXML(dest(5),read_tab("M4B/value_labels.csv"),c(40,14,86),"53648A",height=32)
  sheetXML(dest(6),read_tab("M4B/countries.csv"),c(32,41,21,30),"53648A")
  f <- read_tab("M4A/eligibility_by_country.csv")
  sheetXML(dest(7),f,c(34,29,pmax(15,nchar(names(f)[-(1:2)])+3)),"147977",freeze=2)
  sheetXML(dest(8),read_tab("M4B/online_languages.csv"),c(36,15,45,15),"8E486A")
  pack(root,outpath(if(valid)"extracts/Ithra_LLM_32787.xlsx" else "extracts/Ithra_Full_40002.xlsx"))
}
excel_container <- function(root,sheet) {
  stopifnot(length(sheet)==8L)
  dir.create(file.path(root,"xl","worksheets"),recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(root,"xl","_rels"),showWarnings=FALSE)
  dir.create(file.path(root,"_rels"),showWarnings=FALSE)
  num <- seq_along(sheet)
  xmlfile(file.path(root,"[Content_Types].xml"),paste0('<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">',
    '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
    '<Default Extension="xml" ContentType="application/xml"/>',
    '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
    '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>',
    paste0('<Override PartName="/xl/worksheets/sheet',num,'.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>',collapse=""),'</Types>'))
  xmlfile(file.path(root,"_rels",".rels"),paste0('<Relationships xmlns="',pns,'"><Relationship Id="rId1" Type="',rns,'/officeDocument" Target="xl/workbook.xml"/></Relationships>'))
  xmlfile(file.path(root,"xl","workbook.xml"),paste0('<workbook xmlns="',xns,'" xmlns:r="',rns,'"><sheets>',
     paste0('<sheet name="',sheet,'" sheetId="',num,'" r:id="rId',num,'"/>',collapse=""),'</sheets></workbook>'))
  xmlfile(file.path(root,"xl","_rels","workbook.xml.rels"),paste0('<Relationships xmlns="',pns,'">',
     paste0('<Relationship Id="rId',num,'" Type="',rns,'/worksheet" Target="worksheets/sheet',num,'.xml"/>',collapse=""),
     '<Relationship Id="rId9" Type="',rns,'/styles" Target="styles.xml"/></Relationships>'))
  xmlfile(file.path(root,"xl","styles.xml"),style_xml())
  dest <- function(i) file.path(root,"xl","worksheets",paste0("sheet",i,".xml"))
  dest
}
