# Four full reports for observed responses

Run this entry point in a fresh copy of the repository. Keep the existing refit folder and its caches in place. The launcher reads the prepared inputs and writes results separately. It does not call imputation, M4G, measurement invariance or the older reporting pipeline.

## On the server

```bash
conda activate ithra
cd "$HOME/Mais/Ithra_Server"
git clone --depth 1 https://github.com/MaisAlkhateeb/Ithra-LLM-Analysis.git observed-reports
cd observed-reports
bash server/observed.sh check && bash server/observed.sh start
bash server/observed.sh status
```

For an existing clone, enter that clone and run `git pull --ff-only` before the check. Use `run` for foreground execution. The background job continues after logout. Repeat `status` in the same directory until it reports COMPLETE. The check reads prepared data and validates eligibility, observed counts, geography and the supplied weights. A missing cache stops the job. No fits are launched to replace a missing file.

The default input is `$HOME/Mais/Ithra_Server/refit-32787/_cache/fy27` with `source.rds`, `study.rds` and `weight.rds`. Set `ITHRA_OBS_SOURCE` to the project directory above `_cache` to change this. Set `ITHRA_OBS_OUTPUT` to change the private output directory. Both variables should be exported before running the launcher.

Linux needs Bash, flock, Rscript and Python 3.9 or newer. The launcher uses the current Python or `ITHRA_OBS_PYTHON`. If dependencies are missing or too old, it uses a separate venv in the private output directory. For offline servers, supply a Python environment with numpy >=1.23, pandas >=2, scipy >=1.10, reportlab >=4 and pypdf >=4. Matplotlib fonts are optional.

## Retrieve the four ZIPs

After COMPLETE, verify integrity on the server.

```bash
cd "$HOME/Mais/Ithra_Server/full-observed-32787/latest"
sha256sum -c *.zip.sha256
```

Download with Windows PowerShell in a new local tab.

```powershell
Set-Location "$HOME\Downloads"
scp.exe 'server2:Mais/Ithra_Server/full-observed-32787/latest/*.zip*' .
foreach ($model in 'M1U','M1W','M2U','M2W') {
    $file = "Ithra_${model}_32787.zip"
    $expected = ((Get-Content "$file.sha256" -Raw -ErrorAction Stop) -split '\s+')[0]
    if ((Get-FileHash $file -Algorithm SHA256 -ErrorAction Stop).Hash -ne $expected) {
        throw "Checksum mismatch for $file"
    }
    Write-Host "Verified $file"
}
```

Open `output/Ithra_Results.pdf` in each archive after extraction. The corresponding workbook is `output/M4D/Ithra_Prevalence.xlsx`. Each ZIP includes separate figures, tables, a report index and an internal checksum manifest. The latest link changes only after all four archives pass validation. Repeat launches reuse a verified set when the reporting files and the two prepared input exports are unchanged. A changed or damaged set triggers a fresh observed run in its own directory.

## Definitions

| Code | Primary summary | Within-country weights |
| --- | --- | --- |
| M1U | Mean of six item agreement percentages | Unit |
| M1W | Mean of six item agreement percentages | Provider allwt |
| M2U | Share with at least four observed endorsements | Unit |
| M2W | Share with at least four observed endorsements | Provider allwt |

The eligible cohort contains 32,787 AI users aged 18–84 with at least four valid ratings. Scores of 3 or 4 on the recoded scale count as agreement. Strong agreement uses 4 only. M1 omits DK separately from each item's denominator. M2 retains all eligible participants in its denominator, and only observed endorsements count toward four. These are different quantities. Regional and overall prevalence average the participating country percentages equally. Pooled respondent summaries are labeled separately. The geographic comparisons are descriptive percentage-point gaps.

M4A and M4B check the cohort and document coding. M4D covers geography, all 1,225 pairs of countries, six age groups and gender. M4E uses the six ordinal ratings for M1 and six binary item indicators for M2 on complete responses. M4F uses available pairs with country bootstrap intervals. M4H covers observed sensitivity checks, including a restriction to all six ratings. Completed imputation results remain a separate sensitivity analysis. No imputation, M4G, invariance fits or confidential prior-study comparisons are bundled.

Only commit the reporting code and its empty workbook layout. Keep the input data, temporary files, logs, aggregate outputs and archives in approved private storage.
