#!/bin/bash
# Fit the VPRM parameters per site-year ("old" VPRM, all FLX_* sites, all years) like
# submit_jobs_tune_VPRM.sh, under a method tag, with extra main_tune_VPRM.py options.
# The paper calibration is V25_DT: DT partitioning, inverse_norm NNSE weight, class
# T_opt = mean of the per-site means, seed 42 (all defaults of main_tune_VPRM.py; the
# flags below are kept for the record). Job files are named job_<folder>_old_<tag>.sh;
# main_tune_VPRM.py refuses to overwrite in variant runs.
#   usage (from VPRM_tools/):  bash submit_jobs_tune_VPRM_weighting.sh <opt_method> [main_tune options ...]
#   central:  bash submit_jobs_tune_VPRM_weighting.sh diff_evo_V25_DT \
#             --partitioning DT --weighting inverse_norm --topt_set sitemean --seed 42
#   T_opt percentile members (XX = 10, 25, 75, 90):
#             bash submit_jobs_tune_VPRM_weighting.sh diff_evo_V25_DT_pXX --partitioning DT --weighting inverse_norm --seed 42
#   SITE (2012, per-site T_opt): FOLDERS="FLX_AT-Neu_... ..." bash submit_jobs_tune_VPRM_weighting.sh diff_evo_V25_DT_SITE \
#             -y --partitioning DT --weighting inverse_norm --seed 42
# Prints the job ids (one per line) to jobids_<opt_method>.txt.
set -euo pipefail
opt_method=$1; shift
extra="$*"

ENV_FILE="$(dirname "$(pwd)")/.env"
[ -f "$ENV_FILE" ] || { echo "ERROR: .env file not found at $ENV_FILE" >&2; exit 1; }
set -a; source "$ENV_FILE"; set +a

base_path="$SCRATCH_PATH"/DATA/Fluxnet2015/Alps/
maxiter=42
tune_env="$SCRATCH_PATH/conda_envs/pyrealm311"
mkdir -p logs   # Slurm does not create the --output folder
ids="jobids_${opt_method}.txt"
[ -e "$ids" ] && { echo "ERROR: $ids exists" >&2; exit 1; }

for folder in $(find "$base_path" -maxdepth 1 -type d -name "FLX_*" | sort); do
    folder_name=$(basename "$folder")
    # optional: FOLDERS="FLX_a FLX_b" restricts the run to those sites (e.g. the SITE calibration)
    if [ -n "${FOLDERS:-}" ] && ! grep -qw -- "$folder_name" <<< "$FOLDERS"; then continue; fi
    if ls "$folder"/*_optimized_params_old_${opt_method}_${maxiter}.xlsx >/dev/null 2>&1; then
        echo "skip $folder_name: ${opt_method} output exists"; continue
    fi
    job="job_${folder_name}_old_${opt_method}.sh"
    [ -e "$job" ] && { echo "ERROR: $job exists" >&2; exit 1; }
    cat <<EOS >"$job"
#!/bin/bash
#SBATCH --job-name=tune_${opt_method}_${folder_name}
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2G
#SBATCH --time=120
#SBATCH --output=logs/${folder_name}_old_${opt_method}_%j.out

set -euo pipefail
set -a; source "$ENV_FILE"; set +a
module purge
module load \$CONDA_MODULE
eval "\$(conda shell.bash hook)"
conda activate "$tune_env"

srun python -u main_tune_VPRM.py -p "$base_path" -f "$folder_name" -i "$maxiter" -m "$opt_method" -v "old" $extra
EOS
    sbatch --parsable "$job" | tee -a "$ids"
done
