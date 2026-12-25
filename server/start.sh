#!/usr/bin/env bash
# Login node launcher. Source publication and computing are independent.
set -euo pipefail
umask 077
cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
unset GH_TOKEN GITHUB_TOKEN
mode=auto
publish=yes
while [[ $# -gt 0 ]]; do
  case "$1" in
    --local) mode=local; shift ;;
    --slurm) mode=slurm; shift ;;
    --no-publish) publish=no; shift ;;
    *) break ;;
  esac
done
if [[ $# -eq 0 ]]; then set -- prepare; fi
jobs=()
for s in "$@"; do
  case "$s" in
    invariance) jobs+=(inv-configural inv-thresholds inv-loadings) ;;
    prepare) jobs+=(M4A M4B Excel M4C check) ;;
    item-revisions) jobs+=(item-check item-v2-1a item-v2-1b item-v3-1a item-v3-1b item-v4-1a item-v4-1b item-compare) ;;
    bayes-four) jobs+=(bayes-check bayes-1a bayes-1b bayes-2a bayes-2b bayes-compare) ;;
    paired) jobs+=(M4A M4B models verify workbook) ;;
    observed) jobs+=(M4D verify workbook M4E M4F bootstrap figures M4G M4H tables report) ;;
    item-check|item-v2-1a|item-v2-1b|item-v3-1a|item-v3-1b|item-v4-1a|item-v4-1b|item-compare|workbook|models|verify|adjusted|M4A|M4B|Excel|M4C|MI-ordinal|MI-pmm|M4D|comparison|weights|M4E|CFA|refit-check|inv-configural|inv-thresholds|inv-loadings|refit-verify|M4F|bootstrap|figures|M4G|bayes|bayes-check|bayes-full|posterior-full|bayes-holdout|bayes-1a|bayes-1b|bayes-2a|bayes-2b|bayes-compare|M4H|posterior|mixed|mi-plot|tables|report|check) jobs+=("$s") ;;
    *) echo "Unknown stage $s. See README.md" >&2; exit 2 ;;
  esac
done
if [[ $mode == auto ]]; then
  if command -v sbatch >/dev/null; then mode=slurm; else mode=local; fi
fi
mkdir -p logs
unset ITHRA_STAGE
if [[ $publish == yes ]]; then
  if command -v gh >/dev/null && gh auth status --hostname github.com >/dev/null 2>&1; then
    if ! bash server/publish.sh --publish; then
      echo "GitHub upload did not finish. Analysis can still run. See docs/publishing.md." >&2
    fi
  else
    echo "GitHub upload skipped. Sign in with gh on the login node and run bash server/publish.sh --publish." >&2
  fi
fi
if [[ $mode == local ]]; then
  command -v Rscript >/dev/null || { echo "Load R before launching locally." >&2; exit 1; }
  for s in "${jobs[@]}"; do
    Rscript --vanilla run.R "$s" 2>&1 | tee "logs/$s-$(date +%Y%m%d-%H%M%S).log"
  done
else
  command -v sbatch >/dev/null || { echo "Slurm is unavailable." >&2; exit 1; }
  dep=()
  extra=()
  if [[ -n ${ITHRA_ACCOUNT:-} ]]; then extra+=("--account=$ITHRA_ACCOUNT"); fi
  if [[ -n ${ITHRA_PARTITION:-} ]]; then extra+=("--partition=$ITHRA_PARTITION"); fi
  for s in "${jobs[@]}"; do
    allocation=()
    case "$s" in
      item-v2-1a|item-v2-1b|item-v3-1a|item-v3-1b|item-v4-1a|item-v4-1b|bayes-1a|bayes-1b|bayes-2a|bayes-2b|bayes-full|bayes-holdout)
        [[ ${ITHRA_CHAINS:-1} =~ ^[1-4]$ ]] || { echo "ITHRA_CHAINS must be 1 to 4." >&2; exit 2; }
        allocation+=("--cpus-per-task=${ITHRA_CHAINS:-1}") ;;
    esac
    id=$(sbatch --parsable "${allocation[@]}" --job-name="Ithra-$s" "${extra[@]}" "${dep[@]}" server/stage.slurm "$s")
    id=${id%%;*}
    [[ $id =~ ^[0-9]+$ ]] || { echo "Check the submission in squeue." >&2; exit 1; }
    echo "$s submitted as $id"
    dep=("--dependency=afterok:$id")
  done
fi
