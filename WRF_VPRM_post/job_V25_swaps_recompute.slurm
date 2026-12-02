#!/bin/bash
#SBATCH --job-name=V25s_recompute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=60
#SBATCH --array=0-35
#SBATCH --output=logs_V25/V25s_recompute_%A_%a.out
# Round 3, Table 2 analysis: offline fluxes of the one-at-a-time V24->V25 swaps, 6 x 3 res x 2 regimes.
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
TAGS=(V25swap_ENF V25swap_DBF V25swap_MF V25swap_GRA V25swap_CRO V25swap_topt); RES=(1km 9km 54km); SIMS=("" "_cloudy")
i=$SLURM_ARRAY_TASK_ID
tag="${TAGS[$((i / 6))]}"; res="${RES[$(((i % 6) / 2))]}"; sim="${SIMS[$((i % 2))]}"
echo "=== $tag $res '$sim' ==="
srun "$PYTHON" recompute_vprm_fluxes.py -s "2012-01-01 00:00:00" -e "2012-12-31 00:00:00" -r "$res" -t "$sim" \
    --tag "$tag" --params "$WORK_DIR/vprm_params_${tag}.csv"
