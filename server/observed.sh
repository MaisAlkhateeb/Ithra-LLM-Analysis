#!/usr/bin/env bash
# Four aggregate-only reports. No changes to previous outputs or to tracked files.
set -euo pipefail
umask 077
here=$(cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
base=${ITHRA_SERVER_ROOT:-"$HOME/Mais/Ithra_Server"}
source_dir=${ITHRA_OBS_SOURCE:-"$base/refit-32787"}
store=${ITHRA_OBS_OUTPUT:-"$base/full-observed-32787"}
mkdir -p "$store"
mode=${1:-status}
case "$mode" in
  status)
    if [[ -s "$store/status.txt" ]]; then cat "$store/status.txt"; else echo "No observed report job yet."; fi
    if [[ -s "$store/run.log" ]]; then tail -n 12 "$store/run.log"; fi
    exit 0 ;;
  start|run|check)
    exec 9>"$store/observed.lock"
    flock -n 9 || { echo "An observed job is active. Use status."; exit 1; } ;;
  worker)
    flock -n 9 || exit 1 ;;
  *) echo "Usage: bash server/observed.sh check | start | status | run"; exit 2 ;;
esac
command -v Rscript >/dev/null || { echo "Activate the project's R environment."; exit 1; }
for n in study weight source; do
  [[ -s "$source_dir/_cache/fy27/$n.rds" ]] || { echo "Missing $n.rds in $source_dir/_cache/fy27. No refit will start."; exit 1; }
done
if [[ "$mode" == start ]]; then
  echo "STARTING observed reports" >"$store/status.txt"
  nohup bash "$here/observed.sh" worker 9>&9 </dev/null >"$store/run.log" 2>&1 &
  echo "Started process $!. Check with bash $here/observed.sh status"
  exit 0
fi
if [[ "$mode" != check ]]; then
  trap 'rc=$?; if ((rc)); then echo "FAILED with exit code $rc. Inspect $store/run.log or the terminal." >"$store/status.txt"; fi' EXIT
  echo "RUNNING observed reports" >"$store/status.txt"
fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
py=${ITHRA_OBS_PYTHON:-python3}
if [[ -x "$store/venv/bin/python" && -z "${ITHRA_OBS_PYTHON:-}" ]]; then py="$store/venv/bin/python"; fi
"$py" -c 'import sys; assert sys.version_info >= (3,9), "Python 3.9 or newer is required"'
if ! "$py" -c 'import numpy,pandas,scipy,reportlab,pypdf
from importlib.metadata import version
for pkg,lower in [("numpy",(1,23)),("pandas",(2,0)),("scipy",(1,10)),("reportlab",(4,0)),("pypdf",(4,0))]:
    assert tuple(map(int,version(pkg).split(".")[:2])) >= lower' >/dev/null 2>&1; then
  echo "Installing report dependencies into a separate private environment"
  if [[ ! -x "$store/venv/bin/python" ]]; then "$py" -m venv "$store/venv"; fi
  py="$store/venv/bin/python"
  "$py" -m pip install --disable-pip-version-check 'numpy>=1.23' 'pandas>=2' 'scipy>=1.10' 'reportlab>=4' 'pypdf>=4'
fi
args=(--source "$source_dir" --out "$store")
if [[ "$mode" == check ]]; then args+=(--check); fi
"$py" "$here/observed_reports.py" "${args[@]}"
