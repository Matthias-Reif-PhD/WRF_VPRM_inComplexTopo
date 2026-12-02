#!/bin/bash
#SBATCH --job-name=sm_extract
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=06:00:00
#SBATCH --array=0
# Round-3 R-8c: domain means and FLUXNET site series for alps_sitemean, both regimes.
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
TAGS=(alps_sitemean)
tag="${TAGS[$SLURM_ARRAY_TASK_ID]}"
for sim in "" "_cloudy"; do
  srun "$PYTHON" extract_wrf_domains_mean_timeseries.py -s "$start_date" -e "$end_date" -t "$sim" --tag "$tag"
  srun "$PYTHON" extract_SITE_timeseries.py -s "$start_date" -e "$end_date" -t "$sim" --tag "$tag"
done
