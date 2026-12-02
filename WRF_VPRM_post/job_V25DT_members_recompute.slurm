#!/bin/bash
#SBATCH --job-name=V25DTm_recompute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=60
#SBATCH --array=0-23
#SBATCH --output=logs_V25/V25DTm_recompute_%A_%a.out
# Round 3: offline VPRM fluxes of the V25 T_opt percentile members (tags V25_pXX), 4 x 3 res x 2 regimes.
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
TAGS=(V25_DT_p10 V25_DT_p25 V25_DT_p75 V25_DT_p90); RES=(1km 9km 54km); SIMS=("" "_cloudy")
i=$SLURM_ARRAY_TASK_ID
tag="${TAGS[$((i / 6))]}"; res="${RES[$(((i % 6) / 2))]}"; sim="${SIMS[$((i % 2))]}"
echo "=== $tag $res '$sim' ==="
srun "$PYTHON" recompute_vprm_fluxes.py -s "2012-01-01 00:00:00" -e "2012-12-31 00:00:00" -r "$res" -t "$sim" \
    --tag "$tag" --params "$WORK_DIR/vprm_params_${tag}.csv"
