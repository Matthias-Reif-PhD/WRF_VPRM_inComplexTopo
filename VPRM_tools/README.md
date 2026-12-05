# VPRM_tools

Workflows for optimizing VPRM parameters using FLUXNET observations and MODIS satellite data.
Conda env: `pyrealm311` (differential-evolution tuning dependencies; no exported `.yml` in
this repo; the V25_DT fits used SciPy 1.16.0 and NumPy 2.3.2, and SciPy ≥ 1.15 is required). Despite their names, `../VPRM_tools_pre.yml` and `../VPRM_tools_post.yml` are
**not** this directory's env files -- they're named for the pipeline's pre-/post-processing
stages and set up `WRF_VPRM_pre/pyVPRM/`'s `pyvprm4` and `WRF_VPRM_post/`'s `wrf_vprm`
envs respectively (see the root `.env`'s `CONDA_ENV_PYVPRM`/`CONDA_ENV_WRF_VPRM`).

## Workflow

### Step 1: Prepare Input Data

**Download FLUXNET2015 data:**
```bash
# From https://fluxnet.org/data/fluxnet2015-dataset/
```

**Generate MODIS time series:**
```bash
Rscript Modis_timeseries_FluxNet.r
```

### Step 2: Upload to HPC Cluster

```bash
zip FLX_AT-Mie_files.zip FLX_AT-Mie_M*
mv FLX_AT-Mie_files.zip "$SCRATCH_PATH"/DATA/Fluxnet2015/
```

### Step 3: Run Parameter Optimization

```bash
bash submit_jobs_tune_VPRM_weighting.sh diff_evo_V25_DT --partitioning DT --weighting inverse_norm --topt_set sitemean --seed 42
```
Optimizes the VPRM parameters of every site-year by differential evolution (calibration
V25_DT, the paper; the commands for the percentile members and SITE are in the root
`README.md`). `submit_jobs_tune_VPRM.sh` does the same with the defaults of
`main_tune_VPRM.py`, which are those of V25_DT. Neither overwrites an existing fit.

### runs `main_tune_VPRM.py`
Main optimization script that:
- Reads FLUXNET half-hourly data and MODIS satellite data for each site
- Preprocesses data (QC filtering, missing value handling, variable calculation)
- Calculates vegetation indices (LSWI, EVI) from MODIS bands
- Optimizes VPRM parameters using differential evolution algorithm and NNSE
- Supports multiple VPRM versions (old/new formulation) and target variables (NEE, RECO, GPP)
- Evaluates results using regression metrics (RMSE, R², NNSE)
- Generates diagnostic plots and saves optimized parameters to Excel files

**Dependencies (codes used by `main_tune_VPRM.py`):**
- `VPRM.py`: VPRM model implementations (old/new versions, RECO/GPP calculations)
- `pModel.py`: P-model for sub-daily GPP predictions (alternative to VPRM)
- `plots_for_VPRM.py`: Visualization functions for optimization results
- `Modis_timeseries_FluxNet.r`: Pre-processing script to generate MODIS input files


### Step 4: Visualize Results

The fit figures (Fig. 3b and the boxplots of the Supplement) are made by
`WRF_VPRM_post/Fig3b_AppxG10_G11_Topt_tuneParam.py` (`FIGAPPX_VERSION`, default `V25_DT`).

### Other Key Scripts

- `Modis_timeseries_FluxNet.r`: Extract MODIS time series for FLUXNET sites
- `submit_jobs_tune_VPRM_weighting.sh`: Submit the parameter optimization jobs with explicit
  `main_tune_VPRM.py` options (used for every V25_DT fit)
- `submit_jobs_tune_VPRM.sh`: The same with the default options
- `submit_jobs_tune_SITE.sh`: Site-specific-parameter tuning jobs (the "SITE" parameter set used
  in Table 1's FLUXNET evaluation, distinct from the domain-wide "ALPS" set)
- `diag_round3_weighting_params.py`: compares the fitted parameters of two fit tags
  (`csv_diag/`)

### Topt-percentile ensemble (5-member sensitivity, feeds Figs. 3b/5/7/10/11's shaded bands)

The GPP-based $T_\text{opt}$ per-site-year fits (`WRF_VPRM_post/Fig3a_Topt_perSiteYear_fit.py`
and `Fig3b_AppxG10_G11_Topt_tuneParam.py`, run after `main_tune_VPRM.py`) produce raw
per-site-year dumps, from which the 5-member (p10/p25/p50/p75/p90) percentile ensemble
used throughout the paper's uncertainty bands is built:

- `topt_percentiles.csv`: per-PFT $T_\text{opt}$ percentiles of the per-site means (from
  `topt_raw_persiteyear.csv`; its p50 column is the V24 central value).
  `derive_topt_members_V25.py` writes `topt_percentiles_V25.csv`, the same table with the
  central column set to the V25 class $T_\text{opt}$ (mean of the per-site means).
- `submit_jobs_tune_VPRM_weighting.sh diff_evo_V25_DT_pXX …`: re-fits PAR0 and lambda per
  site-year with $T_\text{opt}$ fixed at each percentile p10/p25/p75/p90 (the percentile is
  read from the tag; alpha/beta as for the central fit).
- `WRF_VPRM_post/build_member_param_csvs_V25.py`: averages those re-fits as the mean of the
  per-site means (after the R²(NEE) > 0 screening, as for ALPS) and writes
  `WRF_VPRM_post/vprm_params_V25_DT_p{10,25,75,90}.csv`, plus
  `param_percentiles_V25_DT.csv` (PAR0/lambda per percentile, read by Fig. 11).

`WRF_VPRM_post/recompute_vprm_fluxes.py` recomputes the fluxes for each set offline (tags
`V25_DT`, `V25_DT_pXX`; no WRF re-run), and `WRF_VPRM_post/wrfp_blocks_V25.py` writes the
same sets into the WRF-P online channels 9–13.

Up to release v0.4 PAR0/lambda of the p10–p90 sets were not re-fitted but taken at the same
percentile of the per-site means of the central fit, and the class values were medians over
the pooled site-years (removed in v0.5).





