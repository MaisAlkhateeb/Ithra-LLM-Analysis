# Combine vector pages without rasterising the tables. Optional sections appear when they exist.
source("R/common.R")
local({
  parts <- c("Overview","M4D/Figure_1_item_agreement","M4D/Agreement_by_region_age_gender",
             "M4D/Figure_A_global_ranking","M4D/Figure_B_countries_by_region",
             "M4D/Prevalence_comparison","M4E/reliability_and_dimension","Tables",
             "M4F/association_figures","M4F/item_associations","M4F/R9_R12_forest",
             "M4G/gender_forest","M4H/figure_10_item_probabilities","M4H/figure_11_country_intercepts",
             "M4H/imputation_comparison","M4D/Agreement_heatmaps")
  names <- c("Study overview","Overall agreement","Regions, ages and genders","Figure A | Global ranking",
            "Figure B | Within regions","Comparison with earlier studies","Internal consistency and dimension",
            "Results tables","Response distributions and associations","Circular correlation plot","R9 and R12 by country",
            "Adjusted gender contrasts","Exploratory probabilities","Country effects","Imputation sensitivity","Country heatmaps")
  files <- file.path("output",paste0(parts,".pdf"))
  required <- !seq_along(files) %in% c(6,13,14,15)
  if(any(!file.exists(files) & required)) stop("Missing report parts: ",paste(parts[required & !file.exists(files)],collapse=", "))
  keep <- file.exists(files)
  if (!all(file.exists(file.path("input",c("AI_delegation_Fig2.csv","Gaming_Fig1.csv","Social_Fig2_private.csv"))))) keep[6] <- FALSE
  manifest <- data.frame(title=names[keep],path=files[keep])
  write_out(manifest,"Report_order.csv")
  out <- outpath("Ithra_Results.pdf")
  tmp <- tempfile(tmpdir="output",fileext=".pdf")
  on.exit(unlink(tmp))
  if (nzchar(Sys.which("pdfunite"))) {
    status <- system2("pdfunite",shQuote(c(manifest$path,tmp)))
    if (status!=0) stop("pdfunite did not finish.")
  } else {
    need("qpdf")
    qpdf::pdf_combine(manifest$path,output=tmp)
  }
  stopifnot(file.exists(tmp),file.size(tmp)>10000)
  if(!file.copy(tmp,out,overwrite=TRUE)) stop("Close the combined PDF before replacing it.")
  message("Saved ",out)
})
