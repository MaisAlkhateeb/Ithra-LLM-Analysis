# University server guide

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
