# Aggregate tables only. Run after models or M4D. Reuse the project Excel writer.
source("R/common.R")
source("R/excel.R")
local({
  gettab <- function(s) csv_in(outpath(paste0("M4D/paired_",s,".csv")))
  root <- tempfile("models_")
  on.exit(unlink(root,recursive=TRUE))
  dest <- excel_container(root,c("Both models","Guide","M1 by country","M2 by country",
                                  "Regions","Age and gender","Mean scores","M1 all users"))
  teal <- "166C6D"
  navy <- "1C4567"
  purple <- "694C78"
  compare <- function(index,labels,widths,tbl,color=navy) {
    v <- tbl[c("N","Agree_unweighted_pct","Agree_weighted_pct","Agree_difference_pp",
               "Strong_unweighted_pct","Strong_weighted_pct","Strong_difference_pp","Agree_n","Strong_n")]
    v[2:7] <- lapply(v[2:7],round,digits=2)
    names(v) <- c("Valid n","Agree (%) unweighted","Agree (%) weighted","Agree diff. (pp)",
                 "Strong (%) unweighted","Strong (%) weighted","Strong diff. (pp)","Agree n","Strong n")
    sheetXML(dest(index),cbind(labels,v),c(widths,12,rep(16,6),12,12),color,height=32,freeze=min(2L,ncol(labels)))
  }
  labels <- c("Share intimate details","Interact as with a person","Feel less alone",
              "Improve real-world interactions","Need less human contact","Feel understood",
              "Endorse at least four of six items")
  overview <- gettab("models")
  stopifnot(identical(overview$Outcome,c(items,"At least 4")),overview$N[7]==32787)
  compare(1,data.frame(Model=c(paste("M1",items),"M2"),Outcome=labels),c(12,34),overview)
  guide <- data.frame(Topic=c("Study population","Model 1","Model 2","Agree","Strong","Don’t know (DK)",
      "Percentages","Difference (pp)","Counts","Age and gender","Mean scores","M1 all users","Interpretation"),
      Definition=c("32,787 AI users aged 18–84 from 50 countries gave at least four valid ratings. Both models use these participants.",
      "R7–R12 are separate outcomes. Each denominator counts the participants who gave a substantive rating for that item.",
      "Each person enters once. Count at least four endorsements across the six items, separately for each definition.",
      "Somewhat agree or strongly agree. On the original survey these are codes 2 and 1.",
      "Strongly agree only, original code 1. This is a subset of Agree. The two percentages overlap.",
      "DK is excluded from the item denominator and mean rating. It adds no endorsement to the count for Model 2.",
      "Use the original survey weights within each country for the weighted column. Regional and overall rates average country percentages equally.",
      "Weighted minus unweighted in percentage points. All calculations use full precision before display rounding.",
      "Counts are observed participants. In summaries, dividing summed counts gives a pooled percentage that can differ from the equal-country average.",
      "Within each breakdown, only countries with a valid denominator enter the average. Detailed country rows are available in the paired CSVs.",
      "Average the four to six available ratings per person after recoding each as 5 minus the original code. Higher scores indicate greater agreement.",
      "Sensitivity check across all 33,193 confirmed users aged 18–84. The 314 users with one to three ratings contribute where possible. The 92 all-DK users supply none.",
      "The four-of-six rule is descriptive. It does not establish a diagnosis. The seven regions follow the World Bank FY2027 classification."))
  sheetXML(dest(2),guide,c(25,106),navy,height=39)
  i <- gettab("items")
  a <- i[i$Level=="Country",]
  a <- a[order(a$Country,match(a$Item,items)),]
  compare(3,a[c("Country","Item")],c(24,9),a,teal)
  b <- gettab("country")
  compare(4,b[c("Country","Region")],c(24,42),b,purple)
  region <- gettab("region")
  combine <- function(k,x,y,keys,w) {
    y$Item <- "M2: 4 of 6"
    cols <- c(keys,"Item","Countries_present","N",grep("^(Agree|Strong)_",names(y),value=TRUE))
    vals <- rbind(x[cols],y[cols])
    ord <- do.call(order,c(vals[keys],list(match(vals$Item,c(items,"M2: 4 of 6")))))
    vals <- vals[ord,]
    l <- vals[c(keys,"Item","Countries_present")]
    names(l) <- c(keys,"Outcome","Countries")
    compare(k,l,c(w,14,13),vals)
  }
  combine(5,i[i$Level=="Region",],region,"Region",42)
  overall <- function(x) x[x$Level=="Overall" & (x$Gender!="All" | x$AgeGroup!="All"),]
  combine(6,overall(gettab("items_by_age_gender")),overall(gettab("by_age_gender")),
          c("AgeGroup","Gender"),c(14,12))
  s <- gettab("scores")
  s <- s[order(match(s$Level,c("Overall","Region","Country")),s$Region,s$Country),]
  s[5:7] <- lapply(s[5:7],round,digits=4)
  names(s)[7] <- "Difference (points)"
  sheetXML(dest(7),s,c(15,45,25,13,18,18,20),teal,height=30,freeze=2)
  u <- gettab("items_all_users")
  u <- u[order(match(u$Level,c("Overall","Region","Country")),u$Region,u$Country,match(u$Item,items)),]
  compare(8,u[c("Item","Country","Region")],c(10,23,43),u,"A16832")
  zip_excel(root,outpath("M4D/Ithra_Two_Models.xlsx"))
})
