#!/bin/bash
#SBATCH --job-name=V25DT_build
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=20
#SBATCH --output=logs_V25/V25DT_build_%j.out
# Round 3, NT vs DT: tables of the V25 variant fitted against DT (tag diff_evo_V25_DT), central + SITE.
set -euo pipefail
REPO="$HOME/Github/WRF_VPRM_inComplexTopo"
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
PYTHON="$CONDA_ENV_WRF_VPRM/bin/python"
(cd "$REPO/VPRM_tools" && "$PYTHON" -u diag_round3_weighting_params.py diff_evo_V25 diff_evo_V25_DT)
"$PYTHON" -u build_param_csv_V25.py diff_evo_V25_DT V25_DT
"$PYTHON" -u build_site_param_csv.py --tag diff_evo_V25_DT_SITE --ref vprm_params_V25_DT.csv --out vprm_params_site_V25_DT.csv
