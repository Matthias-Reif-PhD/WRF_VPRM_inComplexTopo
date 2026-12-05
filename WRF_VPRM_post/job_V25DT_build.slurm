#!/bin/bash
#SBATCH --job-name=V25DT_build
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=20
#SBATCH --output=logs_V25/V25DT_build_%j.out
# Calibration V25_DT: central and SITE parameter tables from the fits (tags diff_evo_V25_DT, diff_evo_V25_DT_SITE).
set -euo pipefail
REPO="${REPO:-$(cd "${SLURM_SUBMIT_DIR:-$PWD}/.." && pwd)}"  # submit from WRF_VPRM_post/ (or set REPO=...)
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
PYTHON="$CONDA_ENV_WRF_VPRM/bin/python"
"$PYTHON" -u build_param_csv_V25.py diff_evo_V25_DT V25_DT
"$PYTHON" -u build_site_param_csv.py --tag diff_evo_V25_DT_SITE --ref vprm_params_V25_DT.csv --out vprm_params_site_V25_DT.csv
