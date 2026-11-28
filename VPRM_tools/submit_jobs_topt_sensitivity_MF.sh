#!/bin/bash
# ------------------------------------------------------------------
# Percentile sets, step 1 of 2, MF (CH-Lae, round 3): as submit_jobs_topt_sensitivity.sh
# (ENF/DBF/GRA, June 2026) -- re-fit PAR0 and lambda per site-year with Topt fixed at
# each percentile p10/p25/p75/p90 of topt_percentiles.csv (MF row; needs the MF entry
# in main_tune_VPRM.py's Topt-sensitivity loop). p50 == ALPS.
# Step 2: WRF_VPRM_post/build_member_param_csvs.py (class medians -> pXXrt sets).
# ------------------------------------------------------------------
ENV_FILE="$(dirname "$(pwd)")/.env"
[ -f "$ENV_FILE" ] || { echo "ERROR: .env not found at $ENV_FILE" >&2; exit 1; }
set -a; source "$ENV_FILE"; set +a

base_path="$SCRATCH_PATH"/DATA/Fluxnet2015/Alps/
maxiter=42
VPRM_old_or_new="old"
tune_env="$SCRATCH_PATH/conda_envs/pyrealm311"
percentiles=(p10 p25 p75 p90)   # p50 == V24, already done

# MF (CH-Lae) only; ENF/DBF/GRA: submit_jobs_topt_sensitivity.sh (June 2026)
sites_to_tune=(CH-Lae)

folders=($(find "$base_path" -type d -name "FLX_*"))

for pct in "${percentiles[@]}"; do
    opt_method="diff_evo_V24_SW_05_${pct}"
    for folder in "${folders[@]}"; do
        folder_name=$(basename "$folder")
        site_code=$(echo "$folder_name" | sed -E 's/^FLX_([^_]+)_.*/\1/')
        keep=0
        for s in "${sites_to_tune[@]}"; do [ "$s" = "$site_code" ] && keep=1; done
        [ "$keep" -eq 1 ] || continue

        job="job_${folder_name}_${VPRM_old_or_new}_${pct}.sh"
        cat <<EOF >"$job"
#!/bin/bash
#SBATCH --job-name=tune_${site_code}_${pct}
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2G
#SBATCH --time=60

set -euo pipefail
ENV_FILE="\$(dirname "\$(pwd)")/.env"
set -a; source "\$ENV_FILE"; set +a
module purge
module load \$CONDA_MODULE
eval "\$(conda shell.bash hook)"
conda activate "$tune_env"
srun python main_tune_VPRM.py -p "$base_path" -f "$folder_name" -i "$maxiter" -m "$opt_method" -v "$VPRM_old_or_new"
EOF
        sbatch "$job"
    done
done
