#!/bin/bash
#SBATCH --job-name=V25DT_members
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=30
#SBATCH --output=logs_V25/V25DT_members_%j.out
# Calibration V25_DT: member tables p10..p90 (after job_V25DT_build.slurm). The WRF-P
# DATA blocks 9-13 are written separately with wrfp_blocks_V25.py.
set -euo pipefail
REPO="${REPO:-$(cd "${SLURM_SUBMIT_DIR:-$PWD}/.." && pwd)}"  # submit from WRF_VPRM_post/ (or set REPO=...)
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
PYTHON="$CONDA_ENV_WRF_VPRM/bin/python"
VPRM_CALIB=V25_DT "$PYTHON" -u build_member_param_csvs_V25.py
