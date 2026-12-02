#!/bin/bash
#SBATCH --job-name=V25s_extract
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=03:00:00
#SBATCH --array=0-5
#SBATCH --output=logs_V25/V25s_extract_%A_%a.out
# Round 3, Table 2 analysis: domain means (area of analysis) of the V24->V25 swaps, both regimes.
set -euo pipefail
REPO="$HOME/Github/WRF_VPRM_inComplexTopo"
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
module purge
module load $CONDA_MODULE
eval "$("$UIBK_CONDA_DIR/bin/conda" shell.bash hook)"
conda activate "$CONDA_ENV_WRF_VPRM"
PYTHON="$CONDA_ENV_WRF_VPRM/bin/python"
TAGS=(V25swap_ENF V25swap_DBF V25swap_MF V25swap_GRA V25swap_CRO V25swap_topt)
tag="${TAGS[$SLURM_ARRAY_TASK_ID]}"
for sim in "" "_cloudy"; do
  srun "$PYTHON" extract_wrf_domains_mean_timeseries.py -s "2012-01-01 00:00:00" -e "2012-12-31 00:00:00" -t "$sim" --tag "$tag"
done
