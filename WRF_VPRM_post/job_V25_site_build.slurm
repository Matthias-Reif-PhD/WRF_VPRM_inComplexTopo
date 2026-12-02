#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=V25_site_build
#SBATCH --time=30
#SBATCH --output=logs_V25/V25_site_build_%j.out
# Round 3, V25: SITE table of the five d03 towers from the V25 SITE fits (diff_evo_V25_SITE).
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
"$PYTHON" -u build_site_param_csv.py --tag diff_evo_V25_SITE --ref vprm_params_V25.csv --out vprm_params_site_V25.csv
