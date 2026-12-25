# Ithra 2026 | Relational AI use

This project estimates agreement with six adapted statements about AI tools (R7–R12). The two models answer different questions. Each produces estimates with and without the original survey weights on the same respondents.

| Analysis | Outcome | Denominator |
|---|---|---|
| Model 1, individual items | Agreement and strong agreement separately for each item, without a cross-item cutoff | Everyone in the main cohort who rated that item |
| Model 1, continuous score | Participant mean of four to six available ratings, on a 1–4 scale | Main cohort |
| Model 2, four of six | At least four agreements, or at least four strong agreements for the stricter definition | Main cohort, including partial responders |

## Four Bayesian outcomes on the same participants

All four analyses use 32,787 AI users aged 18–84 who rated at least four items. In Model 1, the minimum number of ratings determines eligibility only. Model 2 also requires four endorsements for a positive outcome.

| ID | Server stage | Binary event | Random effects in the revised model |
|---|---|---|---|
| M4G-1A | `bayes-1a` | Agree somewhat or strongly on a given item | Country, country by item, participant |
| M4G-1B | `bayes-1b` | Agree strongly on a given item | Country, country by item, participant |
| M4G-2A | `bayes-2a` | Agree somewhat or strongly on at least four of six items | Country |
| M4G-2B | `bayes-2b` | Agree strongly on at least four of six items | Country |

The Bayesian models use unweighted observed data. The item models omit DK ratings. The classification models count only affirmative responses toward the threshold and retain eligible people who chose DK once or twice. Each participant contributes one binary outcome per classification, so each model needs only a country random intercept. To account for the different opportunities to reach four, the revised classification models add indicators for four and five valid ratings with six as reference. This conditions prediction on response availability. The country-only comparator omits both indicators. Both use a normal intercept prior with SD 2.5 and a half-normal country SD prior with scale 1. The indicator coefficients have independent normal priors with SD 1.5. All normal priors are centred at zero.

The separate `models` and `adjusted` stages retain weighted and unweighted item estimates, the continuous 1–4 mean, both classifications and the corresponding gender regressions. The `verify` stage checks equal averages across 50 countries to two decimal places, including 46.81% unweighted and 46.97% weighted for agreement, and 11.35% and 11.39% for strong agreement. The four Bayesian outcomes are binary. The continuous mean remains a separate analysis.

## Check the item models against the completed run

Use this optional sequence after `bayes-four` finishes. Keep the original prepared cohort and M4G output in the same checkout. The sequence writes to `output/M4G/extensions/`. It leaves the original four fits and both participant classifications untouched.

| Version | What changes for both 1A and 1B |
|---|---|
| Original hierarchical | Each item has a country-specific baseline. All six share the same participant effect. |
| v2 | Adds two coefficients for answering four or five questions, with six as the reference. Both have independent zero-centred normal priors with SD 1.5. |
| v3 | Keeps v2 and allows a different positive loading on the participant effect for each item. The geometric mean loading is one. Five orthonormal contrasts of the log loadings have independent zero-centred normal priors with SD 0.35. |
| v4 | Fits a separate Bayesian log-linear model of the entire observed response pattern for each participant. It retains the country and country-by-item effects. Flexible endorsement counts and pairwise associations replace the normal participant intercept. |

For v4, the likelihood for a person is a categorical distribution over all binary patterns on the items they rated. Its log mass is the sum of country-specific item effects for endorsed items, the response-availability coefficient times the number endorsed, a curve for that count and centred pair products. Subtract the log sum of exponentials over the possible patterns for the same answered subset. The derivatives and probabilities are computed by exact enumeration. There are 22 possible subsets of four to six answered items.

Each of the three count curves has the constant and linear components removed. This gives 12 independent contrasts with zero-centred normal priors of SD 2. For each observed pair, the product uses the two binary responses centred at 0.5. Pair coefficients sum to zero, leaving 14 orthonormal contrasts with zero-centred normal priors of SD 0.5. The other priors match v2. Both country variance components are estimated during sampling. The v4 coefficients have a different interpretation from v3 loadings. Compare predictions on the same outcomes.

The count curves and pair terms explicitly target the full-sample checks. Good in-sample fit on those summaries is expected by design. Give priority to the held-out pattern and count log scores and inspect the separate rating and event Brier scores for tradeoffs. All six candidate fits are exploratory.

These unweighted fits condition on the number of ratings supplied. They omit DK ratings and preserve each person's observed items during prediction. The coefficients for response availability describe associations. They cannot establish why a person chose DK. The models use the same 32,787 participants and the same country-stratified split as the original. Each version fits the full cohort and separately trains on 26,227 people to predict 38,708 ratings from 6,560 other people. Reusing the split makes these comparisons exploratory.

### Run all three revisions on an existing Linux server

From the project directory with the R environment active and four CPUs available, run this block once. The launcher runs each stage in order. It checks and reuses compatible saved chains on restart.

```bash
umask 077
mkdir -p logs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ITHRA_CHAINS=4
nohup bash server/start.sh --local --no-publish item-revisions > logs/item_revisions.log 2>&1 </dev/null &
echo $! > logs/item_revisions.pid
disown
tail -f logs/item_revisions.log
```

Press Ctrl+C to leave the log viewer. Check for `Finished item-compare`. To run a single stage, replace `item-revisions` with its name in the following sequence. Do not run a second job in the same directory while the first is active.

1. `item-check` tests gradients, numerical integration, response masks and nesting.
2. `item-v2-1a` and `item-v2-1b` test response availability.
3. `item-v3-1a` and `item-v3-1b` test the extra item loadings.
4. `item-v4-1a` and `item-v4-1b` fit joint response patterns.
5. `item-compare` assembles the comparisons.

### Read the comparison

Start with `output/M4G/extensions/comparison/performance.csv`. Within each endpoint, lower held-out rating Brier scores and higher log probabilities for complete observed patterns indicate better predictions. The event columns evaluate the implied probability of reaching four observed endorsements. The `count_tv_pct` field is half the sum of absolute differences between observed and predicted held-out frequencies over the 18 bins, divided by 6,560 and multiplied by 100. Lower is better. The original export lacks the count log score and pair checks. Those fields remain missing for the original. The intervals in `paired_changes.csv` resample 50 countries in 5,000 paired replicates conditional on the fitted predictions.

Check `diagnostics.csv` separately from predictive fit. For each endpoint and version, examine `full/predictive_counts.csv` for the 18 possible combinations of ratings supplied and endorsements, and `full/predictive_pairs.csv` for the 15 item pairs. These are pointwise 95% predictive intervals. The 300 country-by-item rates can fit well even if the joint responses do not. An extreme tail (below 0.025 or above 0.975) flags model mismatch. A zero means no replicate reached the observed discrepancy in 8,000 draws. Do not select a model solely by the number of intervals missed.

## Run all four original Bayesian models

Use the private input setup below. Install R packages once on a permitted node. The server needs a C++ compiler and make. Each fit runs four chains. With one CPU, set `ITHRA_CHAINS=1` to run them sequentially. With four allocated CPUs, use the commands below. The launcher requests the configured CPUs for the sampling stages on Slurm.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export ITHRA_CHAINS=4
Rscript --vanilla install.R import bayes
bash server/start.sh --no-publish M4A M4B models verify adjusted bayes-four
```

For an existing current project with M4A and M4B complete, run the following in an allocated Linux CPU shell. Stop if any stage fails. For Slurm use the single command above to preserve dependencies. The `bayes-four` shortcut expands to the six stages below.

```bash
bash server/start.sh --local --no-publish bayes-check
bash server/start.sh --local --no-publish bayes-1a
bash server/start.sh --local --no-publish bayes-1b
bash server/start.sh --local --no-publish bayes-2a
bash server/start.sh --local --no-publish bayes-2b
bash server/start.sh --local --no-publish bayes-compare
```

The 1A stage runs the existing `bayes-full`, `posterior-full` and `bayes-holdout` stages. Compatible saved fits are reused. The 1B pilot holds the interaction SD at 0.25 only while constructing the initial point and scaling for the sampler. Sampling estimates this SD freely. Full and training fits use separate files. Each fit keeps 2,000 draws per chain after 2,000 warmup iterations. Inspect `output/M4G/hierarchical/` for 1A and the sibling folders `1B/`, `2A/` and `2B/` for the other outcomes.

### How to compare predictions

All six comparison tables are in `output/M4G/comparison/`. One within-country split keeps every participant's ratings together. Training uses 26,227 people. Evaluation uses 6,560 different people with 38,708 observed ratings. Performance here describes new respondents in the same 50 countries, conditional on which items they answered. The evaluation pools held-out observations, while descriptive prevalence gives equal weight to countries.

- `overall.csv` and `by_country.csv` compare each revised model with its own baseline. Lower Brier scores and higher log scores favour a model. For 1A and 1B, Brier scores are per observed rating and log scores are per person's joint response pattern. For 2A and 2B, both are per person. Compare columns within an outcome.
- `same_outcome.csv` compares predictions of exactly the same four-of-six events. It sums joint probabilities over the compatible outcomes of the six items from 1A or 1B, integrating over the participant effect. Compare those probabilities with direct estimates from 2A or 2B. The table includes results by country and number of ratings.
- `paired_changes.csv` gives paired differences and 95% percentile intervals from 5,000 country resamples. These intervals condition on the split and fitted models. They omit refitting uncertainty.
- `diagnostics.csv` covers full and training fits. `predictive_checks.csv` reports full-sample predictive checks. Inspect both country cells and endorsement counts. Good chain diagnostics alone cannot establish predictive fit or validate a clinical cutoff.

## Quick run on a university server

Use a fresh folder for this version. Keep the two original Excel workbooks on approved private storage. Place one case workbook and one code book in `input/` or set `ITHRA_DATA` and `ITHRA_KEY` to their absolute paths. Run the following from the project root with R loaded. This uses the CPU. A system zip command or the R package zip is needed only for the workbook.

```bash
bash server/start.sh --no-publish paired
```

This runs M4A, M4B, models, verify and workbook in order. The launcher submits dependent Slurm jobs when available. Otherwise it runs locally. For direct execution on an allocated CPU node use the following.

```bash
Rscript --vanilla run.R M4A
Rscript --vanilla run.R M4B
Rscript --vanilla run.R models
Rscript --vanilla run.R verify
Rscript --vanilla run.R workbook
```

Open `output/M4D/Ithra_Two_Models.xlsx` or `output/M4D/paired_models.pdf` first. The PDF `paired_heatmap.pdf` shows all 50 countries. Full precision is preserved in CSV files. No imputation or regression runs in this quick path.

## How to read the results

1. The original extract has 40,002 distinct respondents. Ages 18–84 leave 39,965. A positive AI-use screen leaves 33,193. Of those, 92 gave six DK answers and 314 gave only one to three ratings. The matched cohort includes 32,787 people with four or more substantive ratings, of whom 30,075 answered all six. The four-response eligibility rule is separate from the four-endorsement outcome.
2. Original codes 1 and 2 count as agreement. Only 1 counts as strong agreement. Both indicators overlap. Recode each valid original code once as 5 minus the code to orient scores toward higher agreement. Neither R11 nor R12 receives another reversal. The score is an available-item mean. Raw code 5 means “Don’t know” (DK). Blanks outside the module agree with survey routing.
3. Model 1 excludes DK from each item denominator and the continuous mean. Model 2 gives a DK no endorsement while keeping eligible partial respondents in the denominator. Four endorsements out of four valid ratings suffice. A person with three endorsements and one disagreement does not meet the rule. The rule describes response patterns and has no established diagnostic interpretation.
4. Within each country, compute 100 times the number endorsing divided by the relevant denominator. The weighted version replaces both counts with sums of `allwt` for exactly the same rows. The difference is weighted minus unweighted in percentage points. Each country with a defined estimate contributes equally to the regional and global averages. Counts indicate sample support. Dividing pooled counts estimates a different quantity. Small cells and differences in coverage deserve caution.
5. The seven regions in `config/regions.csv` follow the [World Bank country groupings](https://datahelpdesk.worldbank.org/knowledgebase/articles/906519-world-bank-country-and-lending-groups) for FY2027. The middle eastern region includes Pakistan. Afghanistan is absent from this survey. Exact ages form six groups from 18–24 through 65–84. Residence region is a separate field.

The item and four-of-six comparisons implement the prevalence definitions proposed by Ala Yankouskaya. Results describe this survey. Survey weighting and the observed agreement threshold alone cannot establish representativeness, comparability across languages or a diagnosis.

## Additional analyses

- `paired_items.csv` gives Model 1 by country, region and overall. `paired_items_all_users.csv` removes the minimum-answer requirement. It includes any available answers from the 314 respondents with one to three ratings. All-DK users contribute no valid answers. `paired_scores.csv` contains continuous means in score units.
- `paired_country.csv`, `paired_region.csv` and `paired_overall.csv` give Model 2. Both models include separate age, gender and joint breakdowns. `paired_definitions.csv` compares six descriptive definitions. The original pooled plots and complete-case five-item tables remain secondary comparisons.
- M4C audits DK patterns and replays observed missingness patterns on complete responses. It counts explicit DK codes in individual source questions, with separate checks for questions answered by all screened users. The question list can differ from a consolidated workbook. The imputation predictors include the other items, age, gender, education, country, children, AI familiarity, chat frequency, AI attitudes, loneliness, mood, social connection and DK use elsewhere.
- Ordinal MICE and predictive mean matching run independently. Each uses 20 imputations with at least 20 iterations. Only the one or two DK cells per eligible partial respondent are imputed. Original eligibility stays fixed. Inspect diagnostic traces and events. Imputation assumes conditional missingness at random. DK may represent genuine uncertainty. M4H compares observed estimates with available runs. Equal-country paired results are averages of point estimates across completions. The separate Rubin-pooled respondent estimates use country-clustered variance.
- `adjusted` fits parallel models for gender differences. Logistic fits cover both agreement definitions at item and four-of-six level. A linear fit estimates the difference in the mean rating. The age spline, country indicators and country-clustered standard errors are held fixed. Holm adjustments cover 15 comparisons per weighting approach. These conditional associations have a different interpretation from equal-country prevalence. M4E and M4F retain their original unweighted psychometric and correlation analyses.

## Fresh cohort refits

For ordinal MICE, PMM and both constrained measurement models, use the
[server refit instructions](docs/server.md#refit-imputation-and-measurement-invariance-on-the-eligible-cohort).
In a fresh clone with the original workbooks linked under `input/`, run
`Rscript --vanilla install.R import impute cfa` and then `bash server/refit.sh start`.
Check with `bash server/refit.sh status`. This workflow fits both imputations
on the 32,787 eligible users and refits the configural, equal-threshold and
equal-threshold-plus-loading models on available ordinal responses in the
same cohort. It stores checkpoints privately and verifies the aggregate
tables before packaging them. The separate legacy `CFA` stage uses the
30,075 complete cases.

## Full analysis

Run the two original survey workbooks from RStudio by opening `Ithra.Rproj` and sourcing `start.R` for the extracts and missingness review. Use the [server instructions](docs/server.md) for package installation, Slurm and optional jobs.

```bash
bash server/start.sh --no-publish prepare observed
```

The observed sequence also produces the paired results. Imputation, adjusted comparisons, CFA, mixed models and Bayesian sampling have separate commands. Keep server output from older cohorts in a separate directory.

## Stage index

Use `Rscript --vanilla run.R M4A` with the stage name of your choice. Each script writes to its own folder in `output/`. Run M4A and M4B first in a new project. Each successful stage records its R session under `output/run_info/`.

| Stage | Work | Output or prerequisite |
|---|---|---|
| M4A | Study design, prior use, age and eligibility | Country flow, routing and review of China, Australia and Germany |
| M4B | Labels, codes, scoring in a private cache, inconsistencies, item wording and age mapping | Three CSV extracts, source map, codebook and flags |
| Excel | Two eight-sheet workbooks | Full survey and eligible respondents |
| M4C | Missingness before imputation | Blank and DK counts, response patterns and thresholds by country |
| check | Validate IDs, eligibility, items, scores and extract structure | Run after the four steps above |
| models | Two definitions, each with and without survey weights | Run after M4B |
| verify | Reconstruct both models from raw codes and test boundary cases | After models or M4D |
| workbook | Eight sheets of paired aggregate estimates | After models or M4D |
| adjusted | Paired age- and country-adjusted regressions | After M4B |
| M4D | Agreement by country, region, age and gender, Table 1, item and participant denominators, figures A and B | Private reference tables add the earlier studies |
| comparison | Editable Excel study comparison | After M4D with three private reference tables |
| M4E | Cronbach alpha, ordinal omega, item diagnostics, parallel analysis and factor loadings | Complete respondents |
| M4F | Pairwise associations, item contrasts, R9 vs R12, country synthesis and circular plot | Pair-specific valid responses |
| bootstrap | Resample countries and preserve all pairs in each sample | Separate from the point estimates |
| figures | Reliability and association plots | After M4E, M4F and bootstrap |
| M4G | Gender differences by item and mean score, with age and country adjustment | Separate logistic and linear regressions |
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
| weights | Both paired models and a separate audit of provider weights |
| CFA | Ordinal factor analysis by country and tests of measurement invariance |
| mixed | Separate mixed regressions for gender contrasts |
| bayes | Four-chain country-intercept model of observed item counts |
| posterior | Chain diagnostics, replicated counts and model figures after bayes |
| bayes-check | Synthetic integration, dependency, scoring and threshold tests |
| bayes-full | Country, country-by-item and participant effects |
| posterior-full | Sampling diagnostics and two predictive checks for the hierarchical model |
| bayes-holdout | Independent comparison on participants excluded from both training sets |

Re-run `tables` and `report` after `posterior`. Re-run `report` after `mi-plot`. Inspect the diagnostics before interpreting any model.

## M4G-1A in detail

Use a CPU with a working R development toolchain, make and a C++ compiler. Run these commands from the project root in an allocated Linux shell. The first two preparation stages need the private workbooks. They can be skipped when the current FY2027 cache is already present. Leave ITHRA_CHAINS at 1 on a single CPU. Set it to 4 only when four cores are allocated.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export ITHRA_CHAINS=1
Rscript --vanilla install.R bayes
bash server/start.sh --local --no-publish bayes-check
bash server/start.sh --local --no-publish M4A M4B
bash server/start.sh --local --no-publish bayes-full
bash server/start.sh --local --no-publish posterior-full
bash server/start.sh --local --no-publish bayes-holdout
```

The M4G-1A fit uses unweighted, observed item agreement. Each person contributes four to six valid binary responses, with DK omitted item by item. Neither multiple imputation nor the four-endorsement classification enters this likelihood. The original `bayes` and `posterior` stages remain available. For a side-by-side comparison on the fitted sample, run those stages once before `posterior-full`. Reuse compatible baseline results where available. The holdout job fits both versions independently.

For respondent i in country c, the log odds of agreeing with item j equal `mu[j] + country[c] + interaction[c,j] + person[i]`. All six item intercepts have independent normal priors with mean zero and SD 2.5. The three random effects are independent zero-mean normals with separate SDs. Their half-normal prior scales are 1 for country, 1 for country by item and 2 for person. A numerical guard rejects person SDs above 8. The interaction lets item rankings vary by country. The shared person effect accounts for correlation among answers from the same respondent.

The code integrates the country intercept analytically and the participant intercept numerically over each person's joint responses. It samples the item intercepts, country-specific logits and variance parameters. This avoids saving identifiable individual effects. One synthetic test compares this likelihood and its gradient with direct integration over all 22 allowable response masks. The pilot checks the gradient again and halves the integration step to check numerical accuracy on the actual sample.

Four Hamiltonian Monte Carlo chains each use 2,000 warmup and 2,000 retained draws. Parallelism changes how many chains run at once. Each completed chain is saved separately. Repeat the fit command after an interruption to reuse completed compatible chains. Allow one active fit per output folder. A mismatched chain stops the job. Keep earlier runs separate.

### What to examine

Read the following files under `output/M4G/hierarchical/`. The old country-only results remain in their original folders. All generated files stay on approved research storage.

| File | Interpretation |
|---|---|
| `pilot.csv`, `chain_diagnostics.csv` | Numerical checks, acceptance and energy errors |
| `parameter_diagnostics.csv`, `random_effect_sd.csv` | Posterior means, 95% intervals, rank-based R-hat, bulk and tail ESS. Review R-hat at least 1.01, either ESS below 400 or nonfinite diagnostics. |
| `model_comparison.csv` | Absolute error in percentage points across the 300 cells. Includes the old fit only if all observed country and item counts match. |
| `predictive_cells.csv`, `predictive_counts.csv` | Country and item counts, plus 18 categories of endorsements among people answering four, five or six items |
| `predictive_summary.csv`, `predictive_checks.pdf` | Replications preserve each person's observed items and country, drawing a fresh shared effect per person. Inspect both discrepancy measures. A tail fraction of zero means no replicate reached the observed discrepancy. |
| `holdout/holdout_scores.csv`, `holdout/holdout_items.csv`, `holdout/holdout_diagnostics.csv` | Both models fit the same training set. A fixed split holds out about 20% of people within each country, keeping all their answers together. Lower Brier error per valid item and higher mean joint log probability per person favour a model. |

The full sample checks measure fit to the observed data. The internal holdout assesses new participants in these same countries. It cannot establish performance in a new country or explain why a respondent chose DK. Review the 18 count categories even when country averages fit well. The two models differ in priors as well as random effects. Attribution to a single change would require further comparisons.

## Data access

Keep the original workbooks, article transcriptions, `_cache/`, `output/` and logs on authorised storage. Do not upload the private ZIP to GitHub. Never enter credentials in an R file. The study-specific checks stop on a different export or unexpected counts. For a new survey release, review the mappings, routing and eligibility before adapting the checks.

Review [publication instructions](docs/publishing.md) before sharing code. GitHub contains only the source and mapping files. The original survey, analyses and article transcriptions remain private.
