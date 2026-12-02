#!/bin/bash
#SBATCH --job-name=sm_recompute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=60
#SBATCH --array=0-5
# Round-3 R-8c: recompute ALPS with site-mean aggregation (alps_sitemean), 3 res x 2 regimes.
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
RES=(1km 9km 54km); SIMS=("" "_cloudy")
i=$SLURM_ARRAY_TASK_ID
tag="alps_sitemean"; res="${RES[$(((i % 6) / 2))]}"; sim="${SIMS[$((i % 2))]}"
echo "=== $tag $res '$sim' ==="
srun "$PYTHON" recompute_vprm_fluxes.py -s "$start_date" -e "$end_date" -r "$res" -t "$sim" \
    --tag "$tag" --params "$WORK_DIR/vprm_params_${tag}.csv"
