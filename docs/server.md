# University server guide

## 1. Prepare the folder

Use an approved private directory on the university server. Restrict read access to the authorised team. Extract the private ZIP there. It contains respondent identifiers and confidential survey answers. The GitHub copy contains source files and mappings only. For a code-only setup, create `input/` and copy the original two workbooks there. Leave one version of each. Use a UTF-8 locale.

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

For automatic source publication, sign in through GitHub CLI once on your trusted login machine. The supplied publisher requires the account MaisAlkhateeb. It will create a new private repository if absent. A failed upload does not stop local computations.

```bash
gh auth login --hostname github.com --web --git-protocol https
bash server/start.sh prepare observed
```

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

Submit each line only for the analysis you want. Avoid re-running an active job. These jobs require the cache built by the preparation step. Only the last line below requires the 2026 survey weight variable in the model comparison.

```bash
bash server/start.sh --no-publish MI-ordinal
bash server/start.sh --no-publish MI-pmm
bash server/start.sh --no-publish CFA
bash server/start.sh --no-publish mixed
bash server/start.sh --no-publish bayes posterior
bash server/start.sh --no-publish weights
```

Wait for both imputations, review traces and fallback logs, then run `bash server/start.sh --no-publish M4H mi-plot`. Refresh the final document once relevant jobs have finished with `bash server/start.sh --no-publish tables report`. The publisher only runs from the shell launcher when enabled. The R scripts and compute jobs never access GitHub.

## 5. Preserve a reproducible run

The private project includes an output snapshot. A fresh run will replace corresponding files. Keep a separate copy of that snapshot or rename its output folder before a clean run. For a different source release use a separate project directory. Never combine stale imputation or model files from one sample with results from another. The report includes available optional sections. The supplied posterior files let you rerun diagnostics directly after preparation.

Check the output of `check`. The intended checkpoints are 40,002 distinct IDs, 33,199 prior AI users, 33,102 eligible after the age and response rules, 30,075 complete, 3,027 partial and 194,269 valid item ratings. These checks detect an unexpected source. They do not select people by row order or force sample sizes.
