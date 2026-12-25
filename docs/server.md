# University server guide

## Refit imputation and measurement invariance on the eligible cohort

Use a fresh clone with the two original workbooks in `input/`. Preserve earlier
runs. On a Linux CPU server with Bash, Git, `flock`, GNU coreutils and R, run
the following from the new project root. The background runner uses a single
CPU thread at a time and does not publish anything.

```bash
Rscript --vanilla install.R import impute cfa
bash server/refit.sh start
bash server/refit.sh status
tail -f logs/refit.log
```

Ctrl+C exits the log viewer. The job can continue after SSH disconnects on
servers that permit persistent background jobs. For a foreground allocation
use `bash server/refit.sh run` instead. Use one launch method per clone.
The runner uses workbooks in `input/` and resets external workbook overrides.
Inspect the log after any failure. Repeat `start` in that same folder to resume
after an interruption. The runner checks the source revision, R and package
versions and workbook checksums, rebuilds the cohort, and reuses only compatible
checkpoints. An interrupted CFA restarts its current model. An interrupted
imputation restarts at the last full iteration across all 20 chains.
Use a different clone for intentional changes to source, inputs or packages.

### What runs

| Step | Purpose |
|---|---|
| M4A, M4B, models, verify, M4C | Reconstruct the 32,787 eligible AI users from 40,002 records. Recheck original coding, 50 country comparisons, 30,075 complete ratings sets and 2,712 partial sets. |
| refit-check | Test MI restarts, mismatch rejection, ordinal fallback detection, pair denominators and small ordinal fits. |
| inv-configural | Fit the unconstrained baseline with the same observations and estimator as both constrained steps. |
| inv-thresholds | Impose equal ordinal thresholds across the 50 countries. |
| inv-loadings | Retain equal thresholds and impose equal loadings. |
| MI-ordinal, MI-pmm | Fit two independent chained-equation analyses from the original eligible ratings with 20 imputations and 20 iterations each. |
| M4H, mi-plot, refit-verify | Compare observed, complete-case and imputed estimates. Recompute the 40 completions and check all three measurement models against the current data. |

The imputation models use the expanded predictors described under M4C. Only
3,234 explicit DK cells are filled in each completion. All 193,488 observed
ratings stay fixed. Ordinal regression uses ordered levels 1–4. A logged
fallback to multinomial regression stops that imputation. PMM uses five
donors and type 1 matching. Scores, eligibility and survey weights are never
imputed. Assess conditional missingness assumptions and review trace plots,
logged events, predictor retention and imputed category distributions.
The observed analyses remain the reference.

The invariance sequence uses **observed ordinal responses** with pairwise
missing-data handling, WLSMV, theta parameterisation, standardised factor
identification and Wu–Estabrook identification for ordered items. Each eligible
participant contributes to the items and pairs they rated. Effective pair
counts range from 31,344 to 32,171 across the sample. DK supplies no ordinal
rating. Pairwise estimation can be sensitive to selective missingness.
The two imputation analyses are separate sensitivity analyses. No single
imputation or stack of completions is used for CFA.

Review scaled CFI, TLI and RMSEA, SRMR, changes from the preceding fit,
warnings and all 750 country-specific residuals per model. Absolute residuals
above 0.10 are flagged for review. Successful computation alone does not
establish measurement equivalence. The older `CFA` command uses 30,075
complete respondents. Never compare changes in fit across different samples.

### Separate stages and results

For an alternative step-by-step run in **another fresh clone**, run these
commands in order. The individual stages do not build the runner's archive.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export ITHRA_INV_SAMPLE=pairwise
bash server/start.sh --local --no-publish M4A M4B models verify M4C refit-check
bash server/start.sh --local --no-publish inv-configural
bash server/start.sh --local --no-publish inv-thresholds
bash server/start.sh --local --no-publish inv-loadings
bash server/start.sh --local --no-publish MI-ordinal
bash server/start.sh --local --no-publish MI-pmm
bash server/start.sh --local --no-publish M4H mi-plot refit-verify
```

The `invariance` alias runs all three fit stages. To replicate the earlier
complete-case analysis after the main run, the following optional command
writes to `output/M4E/fy27/complete/` in three separate R sessions.

```bash
ITHRA_INV_SAMPLE=complete bash server/start.sh --local --no-publish invariance
```

The main run saves summaries under `output/refit/`, detailed MI checks under
`output/M4C/fy27/`, observed pair denominators, fit indices and residuals
under `output/M4E/fy27/pairwise/` and sensitivity contrasts under `output/M4H/`.
The background runner creates `Ithra_Refit_32787.tar.gz` and its checksum
after verification. The archive contains selected aggregate outputs, syntax
and trace plots. Keep all results private. Never publish the original data,
private R objects, output folder or logs.

## 1. Prepare the folder

Use a new private project directory. The source archive contains no survey answers. Place a single original case workbook and code book in `input/` or set the environment variables below. Use a UTF-8 locale. Preserve older runs in a separate folder.

The default reader expects the original sparse numeric layout and the 2026 Answer Key. To give explicit paths set `ITHRA_DATA` and `ITHRA_KEY`. If the workbook has been saved again, try `export ITHRA_READER=readxl` with the optional import package. The original case sheet must be named Data. The answer key sheet must be named Answer Key.

## 2. Load R and check tools

Use the R module provided by your university. From inside the project, check `Rscript --version`. R 4.3 or newer is recommended. For the base analysis you need R, a system zip command or R package zip, and pdfunite or the R package qpdf for a single combined PDF. You can still view the individual PDF files without combining them.

```bash
umask 077
cd "$HOME/Ithra_R"
Rscript --vanilla run.R list
bash server/publish.sh --dry-run
```

On a network-enabled login node, install only the optional packages you need. Skip commands for tools already available. For a university package mirror set `ITHRA_CRAN` to its URL. Use the same R version on compute nodes.

```bash
Rscript --vanilla install.R excel report
Rscript --vanilla install.R import
Rscript --vanilla install.R impute cfa mixed
```

The package groups install zip, qpdf, readxl, mice, lavaan, semTools and lme4. No compute job installs software. For a package library outside the default search path, export R_LIBS_USER before running either setup or analysis.

## 3. Launch only the work you need

For both prevalence models only, run the following. The paired sequence uses base R plus zip for Excel. It does not run the slow imputation or Bayesian stages.

```bash
bash server/start.sh --no-publish paired
```

For the separate full observed workflow, use `bash server/start.sh --no-publish prepare observed`. See [publication instructions](publishing.md) for the source-only GitHub workflow.

The default launcher selects Slurm if sbatch is available. Override it with `--local` for an authorised interactive compute session or `--slurm` for a scheduler. Use one invocation for dependent stages, or wait for the previous run to finish before the next invocation. Only one process should write each stage's files. The script accepts `ITHRA_PARTITION`, `ITHRA_ACCOUNT` and `ITHRA_MODULE` for optional local Slurm settings. Check your site's account, memory and time limits. The supplied template requests one CPU, 16 GB and 24 hours per job. Adjust for your cluster. These are initial requests, not measured requirements.

```bash
bash server/start.sh --slurm --no-publish prepare
squeue -u "$USER"
```

After preparation has finished, inspect `output/M4A/eligibility_by_country.csv` and `output/M4C/reconciliation.csv`. In the restricted copy, add the editable comparison workbook after the observed results.

```bash
bash server/start.sh --no-publish observed comparison
```

To run one stage on a server without Slurm, use `Rscript --vanilla run.R M4D`. A failed stage stops the local sequence. Inspect `logs/` and restart at the failed stage after resolving the error. In Slurm, pending jobs depend on success of the original job ID. Check the queue before resubmitting any chain.

## 4. Independent analyses

Submit each line only for the analysis you want. Avoid re-running an active job. These jobs require the cache built by the preparation step. Both models use the weights saved in M4A.

```bash
bash server/start.sh --no-publish MI-ordinal
bash server/start.sh --no-publish MI-pmm
bash server/start.sh --no-publish CFA
bash server/start.sh --no-publish adjusted
bash server/start.sh --no-publish mixed
bash server/start.sh --no-publish bayes posterior
bash server/start.sh --no-publish weights
```

Wait for both imputations, review traces and fallback logs, then run `bash server/start.sh --no-publish M4H mi-plot`. Refresh the final document once relevant jobs have finished with `bash server/start.sh --no-publish tables report`. The publisher only runs from the shell launcher when enabled. The R scripts and compute jobs never access GitHub.

## 5. Preserve a reproducible run

Keep `_cache/`, `input/`, logs and all of `output/` private. Successful stages record R session details under `output/run_info/`. This revision stores intermediate data in `_cache/fy27/`. Use a fresh project directory when moving from the 33,102-person analysis so optional figures, models or imputations from a previous analysis stay separate.

Expect 40,002 distinct IDs, 33,199 prior AI users at all ages, 33,193 aged 18–84 and 32,787 with four or more valid ratings. These include 30,075 complete and 2,712 partial cases. Verify 193,488 observed ratings and 3,234 DK responses. The study-specific checks detect a different input export.
