#!/bin/bash
#SBATCH --job-name=V25DT_fig
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs_V25/V25DT_fig_%x_%j.out
# Round 3: regenerate one paper figure/table script for calibration V25 into plots_V25/
# (a new folder; plots/ and plots_r3/ are left untouched).
#   sbatch --job-name=<name> --export=ALL,FIG_SCRIPT=<script.py>,FIG_ENV="VAR=val VAR2=val" job_V25_fig.slurm
set -euo pipefail
REPO="${REPO:-$(cd "${SLURM_SUBMIT_DIR:-$PWD}/.." && pwd)}"  # submit from WRF_VPRM_post/ (or set REPO=...)
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
export OUTFOLDER="$REPO/WRF_VPRM_post/plots_V25_DT/"
export VPRM_CALIB=V25_DT
export FIGAPPX_VERSION=V25_DT
for kv in ${FIG_ENV:-}; do export "$kv"; done
mkdir -p "$OUTFOLDER"   # plots_*/ is not tracked; a fresh checkout has no output folder
module purge
module load $CONDA_MODULE
eval "$("$UIBK_CONDA_DIR/bin/conda" shell.bash hook)"
conda activate "$CONDA_ENV_WRF_VPRM"
echo "=== $FIG_SCRIPT  OUTFOLDER=$OUTFOLDER  FIG_ENV=${FIG_ENV:-} ==="
srun "$CONDA_ENV_WRF_VPRM/bin/python" -u "$FIG_SCRIPT"
