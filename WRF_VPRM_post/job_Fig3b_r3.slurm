#!/bin/bash
#SBATCH --job-name=fig3b_r3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=6G
#SBATCH --time=02:00:00
set -euo pipefail
REPO="$HOME/Github/WRF_VPRM_inComplexTopo"
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
export OUTFOLDER="$REPO/WRF_VPRM_post/plots_r3/"
module purge
module load $CONDA_MODULE
eval "$("$UIBK_CONDA_DIR/bin/conda" shell.bash hook)"
conda activate "$CONDA_ENV_WRF_VPRM"
srun "$CONDA_ENV_WRF_VPRM/bin/python" Fig3b_AppxG10_G11_Topt_tuneParam.py
