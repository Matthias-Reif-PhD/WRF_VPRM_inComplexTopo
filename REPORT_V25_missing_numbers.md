# V25 numbers the paper text still needs

Round 3, 2026-11-29; request: `PROMPT_cluster_V25_missing_numbers.md`. This is read-only analysis of existing outputs, plus two new diagnostic runs (item 2 and the Fig. 11 dumps of item 3). Nothing was re-fitted or committed.

- **Script:** `WRF_VPRM_post/diag_round3_V25_missing_numbers.py`, which writes all values in long format to `WRF_VPRM_post/csv/diag_round3_V25_missing_numbers.csv`.
- **"V24 (recomputed)"** uses the same method as the V25 column. Every value the paper or response quotes is reproduced within rounding, so the V25 column is comparable.
- **Units:** µmol m⁻² s⁻¹ unless stated otherwise.

## 1. Day/night split of Δres NEE (Sect. 3.2.1, 3.2.2)
**Method:**
- **Data:** domain-mean series over the area of analysis (`csv/timeseries_domain_averaged_recalc_{topt_p50,V25}…`, DEFAULT `…_REF…`).
- **Day/night:** each **hourly timestep** is classified by its own 1 km S↓ (night: S↓ = 0, day: S↓ > 0), and the mean is taken over the 12 days of a regime.
- **Why per timestep:** a composite of the diurnal cycle does not reproduce the daytime values of the paper.
- **Sign:** "source weaker" means a negative Δres at night; "sink weaker" means a positive Δres by day.

| Quantity | V24 (paper) | V24 (recomputed) | V25 |
|---|---|---|---|
| Clear, nighttime source weaker by, 9 km | 0.35 | 0.353 | 0.339 |
| Clear, nighttime source weaker by, 54 km | 0.36 | 0.363 | 0.339 |
| Clear, daytime sink weaker by, 9 km | 0.14 | 0.141 | 0.147 |
| Clear, daytime sink weaker by, 54 km | 0.32 | 0.324 | 0.317 |
| Cloudy, nighttime source weaker by, 9 km | 0.12 | 0.120 | 0.106 |
| Cloudy, nighttime source weaker by, 54 km | 0.10 | 0.099 | 0.080 |
| Cloudy, daytime sink weaker by, 9 km | — | 0.282 | 0.297 |
| Cloudy, daytime sink weaker by, 54 km | — | 0.925 | 0.955 |

**DEFAULT** (identical in both versions; same source files):

| Sample | night 9 km | night 54 km | day 9 km | day 54 km |
|---|---|---|---|---|
| Clear | 0.236 | 0.253 | 0.119 | 0.228 |
| Cloudy | 0.085 | 0.092 | 0.191 | 0.631 |

## 2. Single-driver swaps (replies R-11a, R-11c)
**Changes to the script:** `WRF_VPRM_post/diag_round3_dT_weighting.py` got `--alps-params` (default `vprm_params_topt_p50.csv`, unchanged) and `--out-suffix`.

**Runs:**
- The response values come from the run with `--method linear`. Only that run reproduces them; `nearest` gives e.g. dGPP_T 54 km −0.45 instead of −0.31.
- V25 was run with linear: `job_V25_dT_weighting_linear.slurm` → `csv/diag_round3_dT_weighting{,_cloudy}_linear_V25.csv`. The `nearest` run for V25 is also there (`…_V25.csv`).
- Daytime = `S1_mean > 0`. Shares are ratios of the means over all hours.

| Quantity | V24 (response) | V24 (recomputed) | V25 |
|---|---|---|---|
| Clear, daytime dGPP_T / dGPP_S / dGPP_total, 9 km | −0.29 / −0.09 / −0.29 | −0.289 / −0.093 / −0.286 | −0.293 / −0.098 / −0.289 |
| Clear, daytime dGPP_T / dGPP_S / dGPP_total, 54 km | −0.31 / −0.18 / −0.51 | −0.308 / −0.180 / −0.509 | −0.311 / −0.190 / −0.492 |
| Cloudy, 54 km, dRECO_T share of dRECO_total | about 80 % | 79.0 % | 86.8 % |
| Clear, vegetation-weighted ΔT 09–13 UTC, 9 km | −0.47 K | −0.466 K | −0.466 K (unchanged) |
| Clear, vegetation-weighted ΔT 09–13 UTC, 54 km | −0.52 K | −0.517 K | −0.517 K (unchanged) |

Further values from the same files:

| Quantity | V24 (recomputed) | V25 |
|---|---|---|
| Clear, dRECO_T share, 9 km / 54 km | 96.4 / 90.6 % | 98.2 / 94.5 % |
| Cloudy, dRECO_T share, 9 km | 92.3 % | 95.0 % |
| Cloudy, daytime dGPP_T / dGPP_S / dGPP_total, 9 km | −0.291 / −0.136 / −0.365 | −0.298 / −0.145 / −0.374 |
| Cloudy, daytime dGPP_T / dGPP_S / dGPP_total, 54 km | −0.445 / −0.555 / −1.053 | −0.455 / −0.587 / −1.072 |

## 3. Temperature and radiation shares (Sect. 3.3, H4, Conclusion 4)
**First-order temperature share** (Δ∂T contribution over the total Δres):
- **Source:** `csv/dPdT_timeseries_2012-01-01 00:00:00_2012-12-31 00:00:00_1km_{recalc_topt_p50,recalc_V25,REF}{,_cloudy}.csv`, written by `extract_dPdT_timeseries.py`. These are the inputs of `plot_gpp_percent_explained` in `Fig10_dFldT_hourly_mean.py`.
- **Calculation:** columns `d{GPP,RECO}_model_mean_{res}` / `d{GPP,RECO}_real_mean_{res}`, ratio of the means over both regimes. As in `REVISION_NUMBERS.md` Sect. 6, the "38 %" is the mean of the 9 and 54 km values.
- **GPP threshold:** the 5 °C threshold applies to GPP only.

**Linear-perturbation shares:**
- **V24 source:** the per-timestep Fig. 11 components in `csv/linpert/components{,_cloudy}_L2_linpert_{9,54}km-1km_2012-01-01_2012-12-31{,_T2ge5}.csv`.
- **V25 source:** a new run of `Fig11_linPertComp_hourly_mean.py` with `DUMP_LINPERT=1` into `csv/linpert_V25/` (jobs 8418915, 8418916).
- **Calculation:** both regimes pooled; share = |mean component| / Σ|mean components|. The V24 recomputation matches `csv/linpert/linpert_shares_24day.csv` exactly.

| Quantity | V24 (paper) | V24 (recomputed) | V25 |
|---|---|---|---|
| First-order temperature share of Δres GPP, grid points ≥ 5 °C, ALPS | 38 % | 37.5 % (9 km 41.7, 54 km 33.4) | 37.5 % (9 km 41.5, 54 km 33.5) |
| Same, DEFAULT | 42 % | 42.0 % (46.3 / 37.7) | unchanged |
| Temperature share of Δres R_eco, 9 km | about 100 % | 103.4 % | 109.0 % |
| Temperature share of Δres R_eco, 54 km | about 90 % | 92.5 % | 100.2 % |
| Y_T(scale) share of the summed absolute contributions, 9 km | about 55 % (58) | 57.7 % | 54.3 % |
| Y_T(scale) share of the summed absolute contributions, 54 km | about 55 % (54) | 54.4 % | 50.5 % |
| Y_RAD share of the summed absolute contributions, 9 km | 15 % | 15.1 % | 17.1 % |
| Y_RAD share of the summed absolute contributions, 54 km | 27 % | 26.7 % | 28.2 % |

**Also from the same files:**
- **Y_T as a share of the net Δres GPP:**
  - 9 km: 90.7 % (V24) → 91.3 % (V25);
  - 54 km: 66.6 % → 67.7 %.
- **Restricted to T2m ≥ 5 °C:**
  - Y_T gross: 55.3 / 53.1 % → 52.7 / 49.4 %;
  - Y_RAD gross: 7.9 / 11.2 % → 9.5 / 12.2 %.
- **Δres GPP of the components:**
  - 9 km: −0.160 → −0.163;
  - 54 km: −0.412 → −0.417.
- **DEFAULT, R_eco** (unchanged): 106.1 % (9 km) and 88.9 % (54 km).

## 4. Values from the regenerated tables
**Towers:** `/scratch/c7071034/DATA/paper_V25_handoff/plots_final/flux_evaluation_1km_bias_r30.tex`, or `tables_csv/diag_round3_V25_towers.csv` (columns `tag, site, flux, channel, MB, MAE`; `channel == ALPS`).

**Members and seasons:** domain series of the five members (`…recalc_{topt_pXXrt,topt_p50}…` for V24, `…recalc_{V25_pXX,V25}…` for V25), clear and cloudy pooled, as in `Table_par_members_2012_all.tex`.

**Seasonal Δpar:** also in `tables_csv/diag_round3_V25_domain.csv` (rows `regime == pooled`, `var == RECO`, `res == 1km`; columns `dpar_ALPS` for V24 and `dpar_V25`).

| Quantity | V24 (paper) | V24 (recomputed) | V25 |
|---|---|---|---|
| Tower table, ALPS GPP mean bias, range over the five sites | +0.99 to +2.23 | +0.99 to +2.23 | +1.05 to +2.65 |
| ALPS R_eco mean bias changes sign between sites? | yes | yes (3 sites > 0) | yes (only IT-Lav > 0: +1.48) |
| IT-Lav the only site where ALPS does not overestimate the net uptake? | yes | yes (+1.22) | yes (+0.58; all others negative) |
| JJA mean of Δres NEE at 54 km, ALPS | +0.71 | +0.708 | +0.726 |
| Winter (DJF): parameter effect of p10 … p90 on NEE, 1 km | within ±0.02 | −0.023 … +0.019 | −0.022 … +0.019 |
| Does that parameter effect change sign (p10 vs p90) in every season? | yes | yes | yes |
| Δpar R_eco 1 km (DEFAULT − ALPS), DJF | — | −0.60 | −0.32 |
| Δpar R_eco 1 km, MAM | — | −0.93 | −0.59 |
| Δpar R_eco 1 km, JJA | — | −1.57 | −1.25 |
| Δpar R_eco 1 km, SON | — | −1.12 | −0.79 |
| Δpar R_eco 1 km, 24 days | −1.05 | −1.05 | −0.74 |

Member parameter effect on NEE at 1 km (member − central), per season:

| Season | V24 p10 … p90 | V25 p10 … p90 |
|---|---|---|
| MAM | −0.27 … +0.22 | −0.26 … +0.24 |
| JJA | −0.11 … +0.05 | −0.07 … +0.09 |
| SON | −0.17 … +0.15 | −0.17 … +0.16 |
| 24 days | −0.15 … +0.11 | −0.13 … +0.13 |

In V24 the JJA effect was not monotonic (p75 −0.05); in V25 it is (p10 −0.07, p25 −0.03, p75 +0.07, p90 +0.09).

**Note on the seasonal Δpar R_eco:** the claim "of similar magnitude in every season" does not really hold for either version. It ranges over a factor 2.6 in V24 (0.60–1.57) and a factor 3.9 in V25 (0.32–1.25). It is smallest in winter and largest in summer in both. Suggest rewording to "present in every season, largest in summer".

## 5. Parameter values (V25)
**T_opt percentile members:** `VPRM_tools/param_percentiles_V25.csv` (PAR0, λ) and `VPRM_tools/topt_percentiles_V25.csv` (T_opt). The column p50 is the central set (mean of site means). α, β and CRO are those of the central set (`vprm_params_V25.csv`).

| Class | Set | T_opt | PAR0 | λ |
|---|---|---|---|---|
| ENF | p10 | 13.68 | 238.75 | 0.416 |
| ENF | p25 | 14.12 | 234.29 | 0.422 |
| ENF | central | 16.20 | 209.45 | 0.462 |
| ENF | p75 | 17.45 | 198.47 | 0.487 |
| ENF | p90 | 19.69 | 183.02 | 0.536 |
| DBF | p10 | 21.15 | 311.20 | 0.256 |
| DBF | p25 | 21.28 | 306.42 | 0.257 |
| DBF | central | 23.80 | 274.26 | 0.282 |
| DBF | p75 | 25.91 | 257.53 | 0.306 |
| DBF | p90 | 26.76 | 248.37 | 0.316 |
| MF | p10 | 16.49 | 249.07 | 0.233 |
| MF | p25 | 17.90 | 234.13 | 0.245 |
| MF | central | 19.60 | 221.42 | 0.259 |
| MF | p75 | 21.65 | 202.71 | 0.281 |
| MF | p90 | 22.60 | 197.10 | 0.293 |
| GRA | p10 | 15.34 | 265.76 | 0.858 |
| GRA | p25 | 17.01 | 250.50 | 0.888 |
| GRA | central | 18.75 | 242.39 | 0.913 |
| GRA | p75 | 20.85 | 238.88 | 0.941 |
| GRA | p90 | 21.21 | 236.35 | 0.951 |

**SITE, 2012:** `WRF_VPRM_post/vprm_params_site_V25.csv`.

| Site | Class | T_opt | PAR0 | α | β | λ |
|---|---|---|---|---|---|---|
| AT-Neu | GRA | 19.27 | 219.70 | 0.507 | 3.040 | 0.556 |
| CH-Dav | ENF | 16.21 | 116.31 | 0.267 | 0.577 | 0.562 |
| IT-Lav | ENF | 16.17 | 337.63 | 0.118 | 0.010 | 0.282 |
| IT-MBo | GRA | 16.20 | 248.14 | 0.424 | 1.239 | 0.472 |
| IT-Ren | ENF | 14.34 | 423.91 | 0.114 | 1.622 | 0.201 |

The SITE T_opt values are the per-site values and unchanged. IT-Lav β = 0.010 is the lower bound of the fit.
