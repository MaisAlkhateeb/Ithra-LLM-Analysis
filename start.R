# In RStudio open Ithra.Rproj, then run source("start.R").
# Rebuild only the two extracts, three CSVs and eligibility/missingness checks.
local({
  old <- options("ithra.stage")
  on.exit(options(old),add=TRUE)
  for (step in c("M4A","M4B","Excel","M4C","check")) {
    options(ithra.stage=step)
    source("run.R",encoding="UTF-8")
  }
})
