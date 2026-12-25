#!/usr/bin/env bash
# CPU-only, local Linux runner. Start in a dedicated clean clone. No publishing.
set -euo pipefail
umask 077
cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
unset ITHRA_STAGE ITHRA_DATA ITHRA_KEY
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export ITHRA_MI_ITER=20 ITHRA_MI_ITER_POLR=20 ITHRA_MI_ITER_PMM=20
export ITHRA_INV_SAMPLE=pairwise
mkdir -p logs
log=logs/refit.log
state=logs/refit.state
archive=Ithra_Refit_32787.tar.gz
case "${1:-}" in
  status)
    if flock -n logs/refit.lock true; then
      echo "No active refit process."
    else
      echo "Refit is running."
    fi
    if [[ -f "$state" ]]; then cat "$state"; fi
    if [[ -f "$log" ]]; then tail -n 18 "$log"; fi
    exit 0 ;;
  start)
    # Take the lock before returning control to the SSH prompt. The child
    # inherits fd 9 so it owns the same lock until the run ends.
    exec 9>logs/refit.lock
    flock -n 9 || { echo "Refit already running. Use status."; exit 1; }
    command -v Rscript >/dev/null || { echo "Activate the ithra environment first."; exit 1; }
    nohup bash server/refit.sh worker 9>&9 </dev/null >>"$log" 2>&1 &
    echo "Started PID $! in $PWD. See bash server/refit.sh status"
    exit 0 ;;
  run) exec 9>logs/refit.lock ;;
  worker) : ;;
  *) echo "Usage: bash server/refit.sh start | status | run"; exit 2 ;;
esac
flock -n 9 || { echo "Could not lock this run."; exit 1; }
step=setup
record() { printf '%s UTC  PID %s  %s\n' "$(date -u '+%F %T')" "$$" "$1" | tee "$state"; }
trap 'rc=$?; if ((rc)); then record "FAILED at $step (exit $rc)"; fi' EXIT
record "Checking source and inputs"
git diff --quiet HEAD -- || { echo "Use a clean checkout."; exit 1; }
mkdir -p _cache/refit
stamp=_cache/refit/settings
# Bind reruns to the same source, packages, and private workbooks.
{
  git rev-parse HEAD
  Rscript --vanilla -e 'cat(R.version.string,"\n"); for(p in c("readxl","mice","MASS","nnet","semTools","lavaan")) {stopifnot(requireNamespace(p,quietly=TRUE)); cat(p,as.character(packageVersion(p)),"\n")}; stopifnot(packageVersion("mice") >= "3.15.0")'
  sha256sum -- input/*.xlsx
} > "$stamp.new"
if [[ -f "$stamp" ]]; then
  cmp -s "$stamp" "$stamp.new" || { echo "Inputs, code or packages changed. Use a new clone."; exit 1; }
else
  if [[ -e output/M4C/fy27 || -e output/M4E/fy27 || -e _cache/fy27 ]]; then
    echo "Use a new clone to keep pre-existing results separate."; exit 1
  fi
  mv "$stamp.new" "$stamp"
fi
if [[ -e "$archive" && -e "$archive.sha256" ]]; then
  sha256sum -c "$archive.sha256"
  record "COMPLETE. Previously verified archive retained."
  exit 0
fi
stage() {
  step=$1
  record "Running $step"
  Rscript --vanilla run.R "$step"
}
# Recheck eligibility on every restart, even if a sampler already finished.
for job in M4A M4B models verify M4C refit-check; do stage "$job"; done
# A failed model must not discard completed work or block an independent fit.
failed=()
for job in inv-configural inv-thresholds inv-loadings; do
  if ! stage "$job"; then failed+=("$job"); break; fi
done
for method in polr pmm; do
  if [[ "$method" == polr ]]; then job=MI-ordinal; else job=MI-pmm; fi
  p="output/M4C/fy27/${method}_m20_iter20"
  if [[ -s "$p/pooled.csv" && -s "$p/validation.csv" ]]; then
    echo "Already pooled $method. Will recheck against the private fit."
  elif ! stage "$job"; then failed+=("$job"); fi
done
if (( ${#failed[@]} )); then
  step="${failed[*]}"
  echo "Inspect the log and resume with start after resolving $step."
  exit 1
fi
for job in M4H mi-plot refit-verify; do stage "$job"; done
step=archive
git rev-parse HEAD > output/refit/COMMIT.txt
# Explicit aggregate allowlist. Never include .rds, raw workbooks, private
# checkpoints, row-level CSVs, terminal logs or Git metadata.
files=(output/M4A/flow.csv output/M4C/reconciliation.csv
       output/refit/{imputations,invariance,thresholds}.csv output/refit/COMMIT.txt
       output/M4H/{sensitivity,threshold_sensitivity,item_sensitivity,score_sensitivity}.csv
       output/M4H/imputation_comparison.pdf
       output/M4E/fy27/pairwise/{categories,pair_denominators,measurement_invariance,invariance_residuals,residuals_for_review}.csv
       output/M4E/fy27/pairwise/inv-{configural,thresholds,loadings}_parameters.csv
       output/M4E/fy27/pairwise/inv-{configural,thresholds,loadings}_syntax.txt)
for method in polr pmm; do
  p="output/M4C/fy27/${method}_m20_iter20"
  files+=("$p"/{validation,settings,events,predictors_planned,predictors_used,chain_means,chain_variances,pooled,paired_pooled,items_pooled,scores_pooled}.csv "$p/traces.pdf")
done
for file in "${files[@]}"; do [[ -f "$file" && ! -L "$file" ]] || { echo "Review $file"; exit 1; }; done
tar -czf "$archive.tmp" -- "${files[@]}"
tar -tzf "$archive.tmp" >/dev/null
mv "$archive.tmp" "$archive"
sha256sum "$archive" > "$archive.sha256"
record "COMPLETE. Review MI events, traces and residuals in $archive."
