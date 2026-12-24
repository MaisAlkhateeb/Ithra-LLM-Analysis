#!/usr/bin/env bash
#SBATCH --job-name=ithra
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.log
set -euo pipefail
umask 077
cd -- "$SLURM_SUBMIT_DIR"
if [[ -n "${ITHRA_MODULE:-}" ]]; then module load "$ITHRA_MODULE"; fi
command -v Rscript >/dev/null || { echo "Load the university R module first." >&2; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla run.R "${1:?Provide one R stage}"
