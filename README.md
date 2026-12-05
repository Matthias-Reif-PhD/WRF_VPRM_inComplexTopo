# WRF_VPRM_inComplexTopo

Workflow for WRF-VPRM simulations and analysis in complex topography.

## Folder Structure

### **VPRM_tools/**
Workflows for VPRM parameter optimization at FLUXNET sites:
- setup conda environment using "VPRM_tools_post.yml"
- Download FLUXNET2015 data and generate MODIS time series
- Run parameter tuning using differential evolution
- Process results (convert EPS to PNG, organize by site)
- Generate plots comparing optimized parameters with literature values

### **WRF_VPRM_pre/**
Setup and preprocessing steps for WRF/VPRM simulations:
- setup environment from pyVPRM and tools are HPC specific 
- Configure directory structure on home and scratch drives
- Download and process CAMS CO₂ data via CDS API
- Fetch ERA5 boundary conditions
- Reproject CORINE land cover data
- Prepare VPRM inputs (via pyVPRM and vprm_shapeshifter)
- Generate files needed for WRF domain setup and boundary conditions

### **WRF_VPRM_post/**
Post-processing and analysis of WRF-VPRM simulations:
- setup conda environment using "VPRM_tools_post.yml"
- Extract time series data from WRF output (site-level and domain-averaged)
- Generate publication figures and perform correlation/evaluation analyses
- Calculate performance metrics (RMSE, R²) at various resolutions

## Workflow

1. **Pre-processing** (WRF_VPRM_pre/): Set up data and prepare inputs
2. **VPRM Optimization (optional)** (VPRM_tools/): Tune VPRM parameters using FLUXNET observations
3. **WRF Simulations**: Run coupled WRF-VPRM model (scripts in WRF_VPRM_pre/)
4. **Post-processing** (WRF_VPRM_post/): Extract results and generate analysis/figures

## Reproducing the paper (calibration V25_DT)

The paper uses calibration **V25_DT**. The parameter tables are `WRF_VPRM_post/vprm_params_V25_DT.csv`, the four T_opt percentile members `vprm_params_V25_DT_p{10,25,75,90}.csv` and SITE `vprm_params_site_V25_DT.csv`. Scripts select the tables through the environment variable `VPRM_CALIB`; its default is `V25_DT`.

Before you start:

- **Environments.** The fits need SciPy ≥ 1.15 (`differential_evolution(rng=…)`). The V25_DT tables were fitted with SciPy 1.16.0 and NumPy 2.3.2 in the tuning environment `pyrealm311` (pyrealm 2.x; not exported here, see `VPRM_tools/README.md`); another SciPy version can give slightly different fits. The post-processing runs in `wrf_vprm` (`VPRM_tools_post.yml`).
- **Log folders.** Submit the jobs from their own folder. `VPRM_tools/logs/` and `WRF_VPRM_post/logs_V25/` are part of the repository because Slurm does not create the folder named in `--output`.
- **Rebuilding the tables.** `build_param_csv_V25.py`, `build_member_param_csvs_V25.py`, `build_site_param_csv.py` and `VPRM_tools/derive_topt_members_V25.py` never overwrite an existing table, and the repository ships the V25_DT tables. Move them aside before a rebuild (`job_V25DT_build.slurm`, `job_V25DT_members.slurm`) and compare the new ones with `git diff`.

1. **Fits** (`VPRM_tools/`; DT partitioning, inverse-normalized NNSE weight and seed 42 are the defaults of `main_tune_VPRM.py`):
   - Central calibration:
     `bash submit_jobs_tune_VPRM_weighting.sh diff_evo_V25_DT --partitioning DT --weighting inverse_norm --topt_set sitemean --seed 42`.
   - T_opt percentiles of the per-site means: `derive_topt_members_V25.py` writes `topt_percentiles_V25.csv`.
   - Members (`XX` = 10, 25, 75, 90): `bash submit_jobs_tune_VPRM_weighting.sh diff_evo_V25_DT_pXX --partitioning DT --weighting inverse_norm --seed 42`. PAR0 and λ are re-fitted with T_opt fixed at each percentile.
   - SITE: the same script with `diff_evo_V25_DT_SITE -y` and `FOLDERS=` set to the five d03 sites.
2. **Fluxes** (`WRF_VPRM_post/`, Slurm jobs in this order; submit every `job_*.slurm` from `WRF_VPRM_post/`, which is how they find the repository, or set `REPO=`). Each job recomputes GPP, R_eco and NEE offline from the archived WRF fields and extracts domain means and tower series.
   - Central calibration: `job_V25DT_build.slurm`, `job_V25DT_recompute.slurm`, `job_V25DT_extract.slurm`.
   - Members: `job_V25DT_members.slurm`, `job_V25DT_members_recompute.slurm`, `job_V25DT_members_extract.slurm`.
   - Remaining jobs: `job_V25DT_dPdT.slurm`, `job_V25DT_coarse_site.slurm` and `job_V25DT_dT_weighting_linear.slurm`.
   - DEFAULT is read from the online REF channels (`job_extract_*_REF.slurm`, `job_extract_dPdT_timeseries.slurm`).
3. **Figures and tables**: `sbatch --export=ALL,FIG_SCRIPT=<Fig*.py>,FIG_ENV="<VAR=value ...>" job_V25DT_fig.slurm` writes to `plots_V25_DT/`.
   - Settings: `SIM_TYPE=` or `SIM_TYPE=_cloudy` for Fig. 5/6; `FIG10_SIM=` or `FIG10_SIM=_cloudy` for Fig. 11; `DUMP_LINPERT=1` for the linear-perturbation shares; `FIG68_DATE=2012-07-27_05` for the radiation maps of Fig. B1.
   - Run `python ship_tables.py` with the same `OUTFOLDER` after Figs. 5/6 and before Fig. 7, which reads `plots_final/Table_1_domain_averaged_2012.tex` under `OUTFOLDER`; run it once more at the end.
   - The numbers quoted in the text come from `diag_round3_V25DT_missing_numbers.py`, `diag_round3_V25DT_extra_numbers.py` and `diag_round3_dT_weighting.py`.
4. **Online model** (WRF branch `WRF-P`, v0.5):
   - `wrfp_blocks_V25.py` writes the channel 9–13 parameter blocks from the V25_DT tables into a WRF tree that still carries the previous blocks (a second run on a tree it has already written stops at its check).
   - `check_sampleday_V25.py` compares the online sample day with the offline recomputation.
   - `stage_zenodo_wrfout.py` and `zenodo_new_version.py` stage and upload the sample day.

## Changes in v0.5

v0.5 accompanies the third revision of the GMD manuscript. It corrects three errors in the calibration (the weighting of the objective function, the parameters of the percentile calibrations and the hand-set class T_opt) and releases the corrected calibration V25_DT with the matching WRF-P code (channels 9–13). WPS is unchanged and re-released as v0.5 for consistent versioning.

- **Objective function**: the residuals are weighted by the normalized inverse random uncertainty of NEE, as described in the paper. Before, they were multiplied by σ_t.
- **Percentile calibrations p10–p90**: PAR0 and λ are re-fitted with T_opt fixed at each percentile. Before, they were the ranked percentiles of the central fit.
- **Class values**: all five parameters are the mean of the per-site means. The class T_opt is computed in the same way (16.20 / 23.80 / 19.60 / 18.75 °C for ENF / DBF / MF / GRA) and is no longer entered by hand. The fits keep the daytime-partitioned (DT) targets and use a fixed seed.
- **Defaults**: `VPRM_CALIB` defaults to `V25_DT`, and `main_tune_VPRM.py` defaults to `--partitioning DT`.
- **Figures**: Fig. 7 shows the p10 and p90 calibrations in the two percentile slots. The percentile bands are labelled "p25-p75 (ens.)" and "p10-p90 (ens.)", without "ALPS". The Fig. B1 radiation maps were regenerated with the V25_DT PAR0.
- **Cleanup**: the material of the variants that were tested and not used was removed from this release:
  - the V25 NT fits and figures, the site-mean and swap tests and the V24 refit sets;
  - the round-3 diagnostics that the paper does not use;
  - the P-model exploration, including a CLMS API key that should not have been tracked (the key is revoked).

  Kept on purpose: `vprm_params_V25.csv` and the `csv/diag_round3_*` and `VPRM_tools/csv_diag/` comparisons of the NT variant V25 with V25_DT, which document why it was not adopted; the `diag_round3_*` scripts that produce the numbers of the text; and the V24 tables (`vprm_params_topt_p50.csv`, from which `build_param_csv_V25.py` takes the SHB/SAV rows and t_min/t_max, `vprm_params_site.csv`, `vprm_params_recalc.csv`, `vprm_params_newGPP_V24.csv`). The full working state is kept on the branch `revision3-working`.
- **Reproducibility**: the log folders are tracked, and the remaining defaults that still pointed to the NT variant V25 (`FIGAPPX_VERSION`, `ship_tables.py`, `submit_jobs_tune_VPRM.sh`, the local mode of `main_tune_VPRM.py`, `build_param_csv_V25.py`) and to V24 tables (`extract_SITE_timeseries.py`, `recompute_vprm_fluxes.py`, `diag_round3_dT_weighting.py`) now follow `VPRM_CALIB` / V25_DT.

## Changes in v0.4

v0.4 accompanies the second revision of the GMD manuscript. Only the
post-processing changed; the modified WRF and WPS code is identical to v0.3
and is re-released as v0.4 for consistent versioning.

- `extract_dPdT_timeseries.py`: the T2m < 5 °C threshold is applied to GPP only.
  dGPP/dT2m grows unrealistically large near the minimum temperature of
  photosynthesis, whereas dR_eco/dT2m is constant, so R_eco is now evaluated over
  the whole area of analysis. The tracked `csv/dPdT_timeseries_*.csv` were
  regenerated accordingly (GPP columns unchanged).
- `Fig11_linPertComp_hourly_mean.py`: optional dump (`DUMP_LINPERT=1`) of the
  per-timestep linear-perturbation contributions, also restricted to
  T2m >= 5 °C, with an exact temperature-only check. The results and their
  24-day shares were in `WRF_VPRM_post/csv/linpert/` (V24, removed in v0.5; the
  V25_DT results are in `WRF_VPRM_post/csv/linpert_V25_DT/`).
- Round-2 figure and table updates: terrain panel in Fig. 8, temperature
  contribution in front in Fig. 9, distinct markers in Fig. 3b, VPRM class area
  fractions (`vprm_class_area_fractions.py`), and Table D2 referenced to the
  central ALPS calibration.
