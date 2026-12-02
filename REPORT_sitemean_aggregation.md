# R-8c: class values as median of site-years vs. mean of per-site means

Round 3, 2026-11-29. Status: analysis only, nothing in the paper changed yet.

## Question
- **ALPS (published):** T_opt is the mean of the per-site means of a class. PAR0, λ, α and β are the median over all site-years of the class.
- **ALPS-sitemean (tag `alps_sitemean`):** all four parameters are aggregated like T_opt. Everything else is identical: the T_opt values, the central V24 site-year fits, the R²(NEE) > 0 screening (139 of 140 site-years) and the days, area and averaging of Table `par_members`.

## Files (`WRF_VPRM_post/`, uncommitted)
- `build_param_csv_sitemean.py` → `vprm_params_alps_sitemean.csv`, `diag_round3_sitemean_params.csv`. As a check, the script recomputes the medians and reproduces `vprm_params_topt_p50.csv`.
- `job_sitemean_recompute.slurm` (8417719, 3 res × 2 regimes) and `job_sitemean_extract.slurm` (8417720). Outputs are 288 timesteps per directory, as for `topt_p50`.
- `diag_round3_sitemean_domain.py` → `csv/diag_round3_sitemean_domain.csv`, `csv/diag_round3_sitemean_towers.csv`.
- **Reproduction:** the ALPS column reproduces Table 2. 24-day GPP / R_eco / NEE are 3.42 / 2.23 / −1.20 at 1 km, 3.26 / 2.05 / −1.20 at 9 km and 3.03 / 2.04 / −0.99 at 54 km. The tower MB of ALPS reproduces Table `filtered_sites_alps_bias`.

## Parameters (change of the site-mean against the median)
| Class (sites / site-years) | PAR0 | λ | α | β |
|---|---|---|---|---|
| ENF (5 / 36) | 184.5 → 177.9 (−3.5 %) | 0.501 → 0.518 (+3.5 %) | 0.175 → 0.210 (+19.9 %) | 1.705 → 1.443 (−15.4 %) |
| DBF (4 / 24) | 181.5 → 209.6 (+15.5 %) | 0.373 → 0.348 (−6.8 %) | 0.235 → 0.256 (+8.9 %) | 0.887 → 0.720 (−18.8 %) |
| MF (1 / 10) | 228.6 → 246.5 (+7.8 %) | 0.266 → 0.261 (−2.0 %) | 0.202 → 0.201 (−0.3 %) | 2.734 → 2.812 (+2.8 %) |
| GRA (6 / 46) | 245.5 → 252.5 (+2.9 %) | 0.836 → 0.848 (+1.4 %) | 0.390 → 0.362 (−7.2 %) | 1.477 → 1.561 (+5.7 %) |
| CRO (3 / 23) | 364.3 → 386.3 (+6.1 %) | 0.228 → 0.251 (+10.2 %) | 0.234 → 0.247 (+5.4 %) | 1.048 → 1.170 (+11.6 %) |

## Domain, 24 days (clear and cloudy pooled), µmol m⁻² s⁻¹
| | GPP | R_eco | NEE |
|---|---|---|---|
| ALPS, 1 km | 3.424 | 2.229 | −1.196 |
| ALPS-sitemean, 1 km | 3.532 | 2.224 | −1.308 |
| difference at 1 km | +0.108 (+3.1 %) | −0.005 (−0.2 %) | −0.112 (9.4 % stronger uptake) |
| difference at 9 km / 54 km | +3.1 % / +3.5 % | −0.6 % / −0.4 % | 9.5 % / 11.5 % stronger uptake |
| Δres 54 km, ALPS / sitemean | −0.397 / −0.398 | −0.193 / −0.195 | +0.204 / +0.202 |
| Δres 9 km, ALPS / sitemean | −0.169 / −0.176 | −0.177 / −0.186 | −0.008 / −0.010 |
| Δpar (DEFAULT − set), 1 km | −1.260 / −1.367 | −1.054 / −1.050 | +0.205 / +0.318 |

The difference sitemean − ALPS at 1 km per season:
- **GPP:** +1.6 % (DJF), +3.3 % (MAM), +3.2 % (JJA), +2.8 % (SON);
- **R_eco:** −5.1 %, −1.0 %, +1.4 %, 0.0 %;
- **NEE:** 6 %, 16 %, 4 % and 16 % stronger uptake.

## Towers (five d03 sites, 1 km, mean over sites): MB (MAE)
| | GPP | R_eco | NEE |
|---|---|---|---|
| ALPS | +1.43 (3.32) | −0.38 (1.82) | −1.86 (4.41) |
| ALPS-sitemean | +1.55 (3.42) | −0.47 (1.82) | −2.06 (4.48) |

## Reading
- **Domain fluxes:** R_eco is practically unchanged; the α and β shifts of the classes cancel in the domain mean. GPP rises by about 3 %, mainly through DBF and CRO, and that sets NEE: the 24-day net uptake is about 9–11 % stronger. That is the same size as the p10/p90 T_opt calibrations (−12 … +9 %).
- **Resolution effect:** practically unchanged at every grid spacing (54 km NEE +0.204 vs +0.202). The resolution result does not depend on the aggregation.
- **Parameter effect (ALPS vs DEFAULT):** keeps its sign and grows for NEE (+0.21 → +0.32), so H2 is not affected.
- **Towers:** the site-mean set fits slightly worse in GPP and NEE (larger positive GPP bias and NEE bias, slightly larger MAE) and equally in R_eco. The pooled median is therefore not the worse choice at the evaluation sites.
- **Implication for R-8c:** the choice of aggregation moves the domain NEE by about as much as the T_opt percentile choice. It moves the resolution effect by nothing, and it does not improve the fit at the towers.

## Addendum (2026-11-29): NNSE, median over site-years vs mean of per-site means

### (A) Calibration data: 139 site-years at 19 FLUXNET sites, tower-driven VPRM, weighted NNSE (objective function)
Source: `VPRM_tools/diag_round3_medianpair.csv` (27 Nov), evaluated by `VPRM_tools/diag_round3_nnse_compare_siteyears.py`.

| | own site-year optimum | median (ALPS) | site-mean |
|---|---|---|---|
| GPP, median over site-years | 0.858 | 0.837 | 0.833 |
| GPP, mean over sites | 0.843 | 0.811 | 0.809 |
| R_eco, median over site-years | 0.667 | 0.633 | 0.634 |
| R_eco, mean over sites | 0.671 | 0.628 | 0.629 |

- **GPP:** the median fits better in 79 of 139 site-years and at 13 of 19 sites. Per class it is better for DBF and MF and practically equal for ENF and GRA (±0.001); the site mean is better for CRO (0.831 vs 0.809).
- **R_eco:** the median fits better in 78 of 139 site-years but at only 9 of 19 sites.
- **Size:** all differences are ≤ 0.004 in the mean, far below the loss from class values instead of site-year optima (about 0.03–0.04).

### (B) Evaluation: five d03 towers, WRF-driven 1 km runs, 24 days hourly, unweighted NNSE
Source: `WRF_VPRM_post/diag_round3_sitemean_towers_nnse.py` → `csv/diag_round3_sitemean_towers_nnse.csv`.

| mean over towers | median (ALPS) | site-mean | DEFAULT | SITE |
|---|---|---|---|---|
| GPP | 0.525 | 0.513 | 0.651 | 0.686 |
| R_eco | 0.525 | 0.516 | 0.424 | 0.529 |
| NEE | 0.445 | 0.437 | 0.625 | 0.631 |

- **Per tower, median ahead:** GPP at 5 of 5 towers; R_eco at 4 of 5 (not CH-Dav); NEE at 2 of 5, those 2 by +0.02 to +0.03 (AT-Neu, IT-MBo), with the other three within ±0.006.
- **Caveat:** DEFAULT and SITE reach a higher NNSE than either ALPS variant for GPP and NEE. The argument holds only between the two aggregations, not for ALPS against the other sets.
