#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=V25_build
#SBATCH --time=30
#SBATCH --output=logs_V25/V25_build_%j.out
# Round 3, V25: compare the V25 fits with V24 (Phase 2 table) and build vprm_params_V25.csv.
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
(cd "$REPO/VPRM_tools" && "$PYTHON" -u diag_round3_weighting_params.py diff_evo_V25)
"$PYTHON" -u build_param_csv_V25.py
