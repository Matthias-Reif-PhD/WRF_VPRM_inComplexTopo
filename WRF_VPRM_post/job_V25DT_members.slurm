#!/bin/bash
#SBATCH --job-name=V25DT_members
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=30
#SBATCH --output=logs_V25/V25DT_members_%j.out
# Round 3, V25: member tables p10..p90 (after the central table of job_V25_build.slurm),
# the Phase-2 style comparison of the member fits, and the WRF-P DATA blocks 9-13 +
# channel T_opt in /scratch/c7071034/WRF_V25 (branch WRF-P-V25), checked afterwards.
set -euo pipefail
REPO="$HOME/Github/WRF_VPRM_inComplexTopo"
cd "$REPO/WRF_VPRM_post"
set -a; source "$REPO/.env"; set +a
PYTHON="$CONDA_ENV_WRF_VPRM/bin/python"
VPRM_CALIB=V25_DT "$PYTHON" -u build_member_param_csvs_V25.py
(cd "$REPO/VPRM_tools" && "$PYTHON" -u diag_round3_weighting_params.py diff_evo_V25_DT_p10 diff_evo_V25_DT_p25 diff_evo_V25_DT_p75 diff_evo_V25_DT_p90)
