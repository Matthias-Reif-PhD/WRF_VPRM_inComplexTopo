#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=V25DTm_extract
#SBATCH --time=06:00:00
#SBATCH --array=0-3
#SBATCH --output=logs_V25/V25DTm_extract_%A_%a.out
# Round 3: domain means and FLUXNET site series for the V25 percentile members, both regimes.
set -euo pipefail
REPO="${REPO:-$(cd "${SLURM_SUBMIT_DIR:-$PWD}/.." && pwd)}"  # submit from WRF_VPRM_post/ (or set REPO=...)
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
export VPRM_SITE_PARAMS=vprm_params_site_V25_DT.csv   # V25 SITE channel (build_site_param_csv.py)
TAGS=(V25_DT_p10 V25_DT_p25 V25_DT_p75 V25_DT_p90); tag="${TAGS[$SLURM_ARRAY_TASK_ID]}"
for sim in "" "_cloudy"; do
  srun "$PYTHON" extract_wrf_domains_mean_timeseries.py -s "$start_date" -e "$end_date" -t "$sim" --tag "$tag"
  srun "$PYTHON" extract_SITE_timeseries.py -s "$start_date" -e "$end_date" -t "$sim" --tag "$tag"
done
