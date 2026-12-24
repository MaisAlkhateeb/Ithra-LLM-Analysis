# One private editable comparison. The two survey extracts remain unchanged.
source("R/common.R")
source("R/excel.R")
comparison_book <- function(pack=zip_excel,root=tempfile("ithra_compare_")) {
  read4 <- function(name) csv_in(outpath(paste0("M4D/",name,".csv")))
  if (!all(file.exists(file.path("input",c("AI_delegation_Fig2.csv","Gaming_Fig1.csv","Social_Fig2_private.csv")))))
    stop("Use the private project with the three figure transcriptions and run M4D first.")
  tabs <- c("Guide","A and B vs articles","Pooled by region","Pooled by age","Pooled by gender","By country","Study definitions","Item comparison")
  dest <- excel_container(root,tabs)
  on.exit(if(identical(pack,zip_excel))unlink(root,recursive=TRUE))
  guide <- data.frame(Section=c("Use","Population","Reading a percentage","Regional estimates","Figure A","Figure B","Other studies",
    "Study definitions","Item comparison","Interpretation","R7","R8","R9","R10","R11","R12"), 
    Description=c("Private research comparison. The social media article is a review copy. Keep the workbook within the authorised team.",
    "32,787 of 33,193 AI users aged 18–84 provided four to six substantive answers. The remaining 406 contributed fewer than four.",
    "Agreement (%) = 100 × (strongly agree + somewhat agree) / valid. DK means don’t know. The current survey estimates are unweighted.",
    "Region, age and gender percentages pool valid responses. Each country contributes equally in the separate four-of-six tables.",
    "A ranks 50 countries by the arithmetic mean of the six item percentages. Each item contributes equally to this summary.",
    "B ranks the same estimates within seven World Bank FY2027 regions. Filter by Region and sort on B to read each regional ranking.",
    "The 27 additional percentages are from the 2023 survey figures. Blank cells mark the 15 countries absent from the reference figures.",
    "Check the population, event, response scale and source before comparing. Each reference uses its own respondents and weighting.",
    "Country means give each country one vote. Shared 35 restricts all estimates to the countries in the earlier studies. Pooled uses all valid participants.",
    "The articles describe different outcomes. A difference between percentages does not measure a change over time or prevalence of a disorder.",
    "Sharing intimate details with AI tools","Interacting with AI as with a person","Feeling less alone when using AI tools",
    "Improved real-world interactions","Less need to talk to other people","Feeling understood by AI tools"))
  sheetXML(dest(1),guide,c(30,102),"143754",height=40)
  joint <- read4("Figures_AB_all_article_values")
  stopifnot(nrow(joint)==50,sum(joint$Reference_available)==35)
  joint <- joint[c(2,1,11,12,3,4:10,13:39)]
  names(joint) <- c("Country","Region","A global rank","B region rank","Eligible n",paste0(items," (%)"),"Mean (%)",
                    paste0(gsub("_"," ",names(joint)[13:39])," (%)"))
  joint[6:39] <- lapply(joint[6:39],round,digits=2)
  sheetXML(dest(2),joint,c(26,54,12,12,12,rep(12,7),rep(26,27)),"176D74",height=29,freeze=2)
  parts <- c(region="Region",age="AgeGroup",gender="Gender",country="Country")
  for(i in seq_along(parts)) {
    a <- read4(paste0("prevalence_",names(parts)[i]))
    stopifnot(all(a$Valid_n+a$DK_n==a$Eligible_n),all(a$Agree_n==a$Somewhat_agree_n+a$Strongly_agree_n))
    b <- a[c(parts[i],"Item","Eligible_n","Strongly_agree_n","Somewhat_agree_n","Agree_n","Valid_n","DK_n","Agree_pct","Display")]
    b$Agree_pct <- round(b$Agree_pct,2)
    b$Display <- ifelse(b$Display=="Shown","",b$Display)
    names(b) <- c(c("Region","Age in years","Gender","Country")[i],"Item","Eligible n","Strongly agree n","Somewhat agree n",
                  "Agreed n","Valid n","DK n","Agreement (%)","Note")
    sheetXML(dest(i+2),b,c(if(i==1) 54 else 28,10,12,16,17,13,12,11,16,26),"176D74",height=27,freeze=2)
  }
  studies <- read4("Article_comparison")
  names(studies) <- c("Study","Year","Countries","Study n","Population","Event","Items","Basis","Presentation","Source")
  sheetXML(dest(7),studies,c(21,10,12,12,30,28,9,28,26,49),"704A72",height=58)
  av <- read4("Article_item_means")
  for (j in c(4:8,10)) av[[j]] <- round(av[[j]],2)
  av$Review_difference <- ifelse(av$Review_difference,"Check","")
  names(av) <- c("Outcome","Item","Countries","Country mean (%)","Shared 35 (%)","Min (%)","Max (%)",
                 "Paper text (%)","Review","Pooled (%)","Source")
  sheetXML(dest(8),av,c(31,24,12,17,15,12,12,14,13,13,52),"704A72",height=45,freeze=2)
  pack(root,outpath("M4D/Ithra_Prevalence.xlsx"))
}
