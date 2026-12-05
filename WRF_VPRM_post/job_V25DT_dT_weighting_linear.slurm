#!/bin/bash
#SBATCH --job-name=V25DT_dTwlin
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:30:00
#SBATCH --array=0-1
set -euo pipefail
REPO="${REPO:-$(cd "${SLURM_SUBMIT_DIR:-$PWD}/.." && pwd)}"  # submit from WRF_VPRM_post/ (or set REPO=...)
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
module purge
module load $CONDA_MODULE
eval "$("$UIBK_CONDA_DIR/bin/conda" shell.bash hook)"
conda activate "$CONDA_ENV_WRF_VPRM"
SIMS=("" "_cloudy")
srun "$CONDA_ENV_WRF_VPRM/bin/python" diag_round3_dT_weighting.py -t "${SIMS[$SLURM_ARRAY_TASK_ID]}" --alps-params vprm_params_V25_DT.csv --out-suffix _V25_DT --method linear
