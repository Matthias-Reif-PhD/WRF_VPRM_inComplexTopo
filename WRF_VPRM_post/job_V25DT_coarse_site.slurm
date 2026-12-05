#!/bin/bash
#SBATCH --job-name=V25DT_coarse_site
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=04:00:00
#SBATCH --output=logs_V25/V25DT_coarse_site_%j.out
# Round 3: 9 km / 54 km tower series of ALPS V25 (coarse evaluation, EVAL_RES), both regimes.
set -euo pipefail
REPO="${REPO:-$(cd "${SLURM_SUBMIT_DIR:-$PWD}/.." && pwd)}"  # submit from WRF_VPRM_post/ (or set REPO=...)
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
module purge
module load $CONDA_MODULE
eval "$("$UIBK_CONDA_DIR/bin/conda" shell.bash hook)"
conda activate "$CONDA_ENV_WRF_VPRM"
PYTHON="$CONDA_ENV_WRF_VPRM/bin/python"
export VPRM_SITE_PARAMS=vprm_params_site_V25_DT.csv
for sim in "" "_cloudy"; do
  srun "$PYTHON" extract_SITE_timeseries.py -s "2012-01-01 00:00:00" -e "2012-12-31 00:00:00" -t "$sim" --tag V25_DT --res "9km,54km"
done
