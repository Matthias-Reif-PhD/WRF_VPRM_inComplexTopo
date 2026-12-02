#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=V25s_decompose
#SBATCH --time=60
#SBATCH --output=logs_V25/V25s_decompose_%j.out
# Round 3, Table 2 analysis: class decomposition of V25 - V24.
set -euo pipefail
REPO="$HOME/Github/WRF_VPRM_inComplexTopo"
WORK_DIR="$REPO/WRF_VPRM_post"
cd "$WORK_DIR"
set -a; source "$REPO/.env"; set +a
module purge
module load $CONDA_MODULE
eval "$("$UIBK_CONDA_DIR/bin/conda" shell.bash hook)"
conda activate "$CONDA_ENV_WRF_VPRM"
PYTHON="$CONDA_ENV_WRF_VPRM/bin/python"
start_date="2012-01-01 00:00:00"
end_date="2012-12-31 00:00:00"
"$PYTHON" -u diag_round3_V25_decompose.py
