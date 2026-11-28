# VPRM_tools

Workflows for optimizing VPRM parameters using FLUXNET observations and MODIS satellite data.
Conda env: `pyrealm311` (differential-evolution tuning dependencies; no exported `.yml` in
this repo). Despite their names, `../VPRM_tools_pre.yml` and `../VPRM_tools_post.yml` are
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
./submit_jobs_tune_VPRM.sh
```
Optimizes VPRM parameters for both old and new formulations using differential evolution (experimental pmodel option is available).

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

**Generate parameter plots:**
```bash
# plots_for_VPRM_from_excel.ipynb - saves results for all sites
```

### Other Key Scripts

- `Modis_timeseries_FluxNet.r`: Extract MODIS time series for FLUXNET sites
- `submit_jobs_tune_VPRM.sh`: Submit parameter optimization jobs to cluster (runs `main_tune_VPRM.py`)
- `plots_for_VPRM_from_excel.ipynb`: Generate parameter distribution plots from optimization results
- `submit_jobs_tune_SITE.sh`: Site-specific-parameter tuning jobs (the "SITE" parameter set used
  in Table 1's FLUXNET evaluation, distinct from the domain-wide "ALPS" set)

### Topt-percentile ensemble (5-member sensitivity, feeds Figs. 3b/5/7/10/11's shaded bands)

The GPP-based $T_\text{opt}$ per-site-year fits (`WRF_VPRM_post/Fig3a_Topt_perSiteYear_fit.py`
and `Fig3b_AppxG10_G11_Topt_tuneParam.py`, run after `main_tune_VPRM.py`) produce raw
per-site-year dumps, from which the 5-member (p10/p25/p50/p75/p90) percentile ensemble
used throughout the paper's uncertainty bands is built:

- `derive_topt_members.py`: builds `topt_percentiles.csv` (per-PFT $T_\text{opt}$ percentiles
  of the per-site means, from `topt_raw_persiteyear.csv`; p50 pinned to the ALPS value)
- `submit_jobs_topt_sensitivity.sh` (ENF/DBF/GRA sites) and `submit_jobs_topt_sensitivity_MF.sh`
  (CH-Lae): re-fit PAR0 and lambda per site-year with $T_\text{opt}$ fixed at each percentile
  p10/p25/p75/p90 (`opt_method = diff_evo_V24_SW_05_pXX`; alpha/beta as for ALPS)
- `WRF_VPRM_post/build_member_param_csvs.py`: takes the class medians of those re-fits (after
  the R²(NEE) > 0 screening, as for ALPS) and writes the parameter sets
  `WRF_VPRM_post/vprm_params_topt_p50.csv` (ALPS) and `vprm_params_topt_p{10,25,75,90}rt.csv`,
  plus `param_percentiles_rt.csv` (PAR0/lambda per percentile, read by Fig. 11)

`WRF_VPRM_post/recompute_vprm_fluxes.py` recomputes the fluxes for each set offline (tags
`topt_p50`, `topt_pXXrt`; no WRF re-run), and `WRF_VPRM_post/wrfp_percentile_blocks.py`
writes/checks the same sets in the WRF-P online channels 9–13.

Up to release v0.4 PAR0/lambda of the p10–p90 sets were not re-fitted but taken at the same
percentile of the per-site means of the central fit (`derive_param_members.py` →
`param_percentiles.csv` → `vprm_params_topt_pXX.csv`, removed after v0.4).





