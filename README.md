# Ithra 2026 • Relational AI use

Run the six adapted R7–R12 items from the original case workbook and answer key. The primary analysis uses unweighted, observed answers. Interpret each percentage as agreement with one statement among prior AI users with a valid answer to that statement. The items refer to AI tools generally.

## Start in RStudio

Open `Ithra.Rproj`. The restricted project already contains the two original workbooks in `input/` and prepared results in `output/`. The code-only copy requires the original Case Level Data and Code Book XLSX files in `input/`. Keep the workbooks in their original layout. Names ending in copy numbers are accepted.

```r
source("start.R")
```

This prepares the data and checks them. It ends before imputation or regression. To run the prevalence stage in the console after preparation, use the following two lines.

```r
options(ithra.stage = "M4D")
source("run.R")
```

## Start on a university server

Run from the extracted project folder. Read [the server instructions](docs/server.md) for module loading, Slurm and independent jobs. The login launcher attempts a **private code-only upload** to `MaisAlkhateeb/Ithra-LLM-Analysis` when the matching account is signed in with GitHub CLI. See [publication instructions](docs/publishing.md). Add `--no-publish` immediately after the script name to run offline. R scripts themselves never publish.

```bash
bash server/start.sh prepare observed
```

This runs the preparation and observed analyses, one stage per job. On Slurm it connects each job to successful completion of the last one. On a regular R server it runs them in sequence. To stop after the extracts and missingness review, use `bash server/start.sh prepare` alone.

## Stage index

Use `Rscript --vanilla run.R M4A` with the stage name of your choice. Each script writes to its own folder in `output/`. Run M4A and M4B first in a new project. Each successful stage records its R session under `output/run_info/`.

| Stage | Work | Output or prerequisite |
|---|---|---|
| M4A | Study design, prior use, age and eligibility | Country flow, routing and review of China, Australia and Germany |
| M4B | Labels, codes, scoring in a private cache, inconsistencies, item wording and age mapping | Three CSV extracts, source map, codebook and flags |
| Excel | Two eight-sheet workbooks | Full survey and eligible respondents |
| M4C | Missingness before imputation | Blank and DK counts, response patterns and thresholds by country |
| check | Validate IDs, eligibility, items, scores and extract structure | Run after the four steps above |
| M4D | Agreement by country, region, age and gender, Table 1, item and total denominators, figures A and B | Private reference tables add the earlier studies |
| comparison | Editable Excel study comparison | After M4D with three private reference tables |
| M4E | Cronbach alpha, ordinal omega, item diagnostics, parallel analysis and factor loadings | Complete respondents |
| M4F | Pairwise associations, item contrasts, R9 vs R12, country synthesis and circular plot | Pair-specific valid responses |
| bootstrap | Resample countries and preserve all pairs in each sample | Separate from the point estimates |
| figures | Reliability and association plots | After M4E, M4F and bootstrap |
| M4G | Gender differences by item and total, with age and country adjustment | Separate logistic and linear regressions |
| M4H | Sensitivity, bounds and limitations | Repeat after each imputation |
| tables | Render manuscript tables | After M4D, M4E, M4F, bootstrap, figures and M4G |
| report | Combine the tables and plots | After tables and M4H |

### Optional jobs

Run these explicitly. They are independent of the primary calculations.

| Stage | Purpose |
|---|---|
| MI-ordinal | Ordinal chained equations for partial DK responses only |
| MI-pmm | Predictive mean matching in chained equations on the same people |
| mi-plot | Comparison after both MI jobs and a fresh M4H |
| weights | Compare item estimates against the original provider weights under identical rules |
| CFA | Ordinal factor analysis by country and tests of measurement invariance |
| mixed | Separate mixed regressions for gender contrasts |
| bayes | Four-chain country-intercept model of observed item counts |
| posterior | Chain diagnostics, replicated counts and model figures after bayes |

Re-run `tables` and `report` after `posterior`. Re-run `report` after `mi-plot`. Inspect the diagnostics before interpreting any model.

## Analysis rules

- Screen Yes, age 18 through 85 inclusive, and one or more substantive ratings define eligibility. Consistency flags do not remove respondents.
- All six responses use 1 for strong agreement through 4 for strong disagreement. Convert 1–4 to 5 minus the original code once. Keep original codes in the extracts. Treat code 5 as DK separately from blanks. Never reverse R11 or R12 a second time.
- Count agreement from original codes 1 and 2. Divide by all valid codes 1–4 within each group and item. Use six valid ratings for the observed total, ranging from 6 to 24. Keep original units throughout.
- The analysis region is a study grouping of countries defined in `config/regions.csv`. The respondent's residence region is a different variable. Age bands use exact ages. The oldest band contains age 85 only.
- No scale totals, survey weights or imputed responses enter the two survey workbooks or the three extract CSVs. The original online friend ratio is retained. The numeric CSV expands the provider's 100 online-language flags. The other files use a single list of coded selections.

## Data access

Keep the original workbooks, article transcriptions, `_cache/`, `output/` and logs on authorised storage. Do not upload the private ZIP to GitHub. Never enter credentials in an R file. The study-specific checks stop on a different export or unexpected counts. For a new survey release, review the mappings, routing and eligibility before adapting the checks.
