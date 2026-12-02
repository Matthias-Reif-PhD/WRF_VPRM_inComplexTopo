# Residual weighting, T_opt origin and calibration V25 (round 3)

Round 3, 2026-11-29. Task: `PROMPT_cluster_Topt_origin_weighting_check.md`, Parts A and B. Nothing is committed yet (gate G4).

## Summary
- **The uncertainty weighting in the VPRM fits was the opposite of what the paper describes.** Since V15 (2024-08-13), `calculate_NNSE_randunc` multiplied each residual by the NEE random uncertainty σ_t itself, an effective weight of σ_t². Because σ_t grows with the flux magnitude, the largest and most uncertain fluxes counted most. The normalized weight of the paper (Supplement, Eq. for σ_weight,t) never existed in any branch or copy.
- **Two further mismatches turned up during the check:**
  - The fits used DT-partitioned FLUXNET targets, although the paper (and the T_opt derivation and evaluation) use NT.
  - The central T_opt values (ENF 16.42, DBF 23.94, MF 19.60, GRA 18.56) were hand-set and cannot be reproduced from the per-site fits.
- **Calibration V25 corrects all of this:**
  - weight of Eq. (A3);
  - NT targets;
  - class T_opt and class PAR0, λ, α, β as mean of per-site means;
  - fixed seed.
  - It was applied to ALPS, SITE and the four T_opt percentile members. The σ weighting was removed from the code, and V25 is now the default of `VPRM_tools/main_tune_VPRM.py`.
- **Effect on the 24-day domain means at 1 km:**
  - R_eco −14 % (2.23 → 1.91 µmol m⁻² s⁻¹);
  - GPP +3 % (3.42 → 3.52);
  - net uptake +0.41 (NEE −1.20 → −1.61).
- **Effect on the resolution and parameter effects:**
  - The **resolution effect is unchanged** (Δres NEE 54 km +0.20 → +0.22; 9 km ≈ 0).
  - The **parameter effect on NEE triples** (Δpar +0.21 → +0.62). The parameter choice now dominates the 24-day NEE at 9 km **and** at 54 km.
- **At the towers:**
  - SITE fits R_eco and NEE better (MAE 1.65 → 1.18 and 3.19 → 2.99).
  - ALPS overestimates GPP slightly more (MB +1.43 → +1.67).

## Part A: origin of the central T_opt (gate G1)
- **Where the values come from:**
  - The values were set by hand on 2026-06-28 (commit a726214); the computing code was never committed.
  - The same rule (mean of site means, out-of-range site-years kept at the default) reproduces the previous NEE-based dict exactly.
  - On GPP it reproduces MF 19.60 and GRA 18.56, but gives ENF 16.36 and DBF 22.58 (instead of 16.42 / 23.94).
  - WET 20.23 needs wetland FULLSET data that is not on LEO5.
- **Script:** `WRF_VPRM_post/diag_round3_topt_origin.py` (8 fit variants × 5 plausibility ranges × 3 red-flag rules × 2 yellow rules × 5 aggregations). No combination reproduces all four values to 0.01 °C.
- **Decision for V25:** the class T_opt is the mean of the per-site means of `VPRM_tools/topt_raw_persiteyear.csv` (136 non-red site-years, the per-site values of the T_opt table): **ENF 16.20, DBF 23.80, MF 19.60, GRA 18.75 °C**. WET/SAV 20.23, SHB 20 and CRO 22 are unchanged.

## Part B, Phase 1: history of the weighting (gate G2)

| Commit | Date | Change |
|---|---|---|
| d3bf0b8 | 2024-05-14 | RANDUNC/JOINTUNC mean and max only written as output columns |
| ca64c43 | 2024-06-24 | those columns removed |
| **000055f** | **2024-08-13** | "V15 added random uncertainty for weightet NNSE": `calculate_NNSE_randunc` introduced, `numerator = Σ(σ_t·(obs−mod))²`, used by all objective functions |
| ed9c7ec | 2025-02-26 | 80 % availability fallback (w = 1) and zero-denominator guard added; formula unchanged |

- **No normalized weight anywhere:** every branch and the remotes were searched, as were the backup repository `/scratch/c7071034/Github_backup/VPRM_tools` and all `.md`/`.tex` files. There is no min–max normalized weight or any inverse weighting anywhere.
- **All call sites use the same function with the same σ:** all six objective functions (VPRM-old R_eco/GPP, VPRM-new R_eco/GPP, Migliavacca, P-model) use it with σ = `NEE_VUT_USTAR50_RANDUNC`, for both the GPP fit and the R_eco fit.
- **Missing σ:** half-hours with NaN σ silently get weight 0, because `Series.sum` skips NaN.
- **Fallback count:** `VPRM_tools/diag_round3_randunc_fallback.py` → `VPRM_tools/csv_diag/diag_round3_randunc_fallback.csv`. The fallback w = 1 applies in **10 of 140** V24 site-years (10 of 139 after the ALPS screening):
  - CH-Cha 2007, 2011, 2012, 2014 and CH-Fru 2011 (GRA);
  - CH-Oe2 2004–2008 (CRO).
  - Elsewhere, the median share of masked half-hours with a finite σ is 0.995 (minimum 0.817).

### What σ is and why the σ weighting "worked"
- **Definition:** the FLUXNET2015 FULLSET documentation defines `NEE_VUT_USTAR50_RANDUNC` as the *"Random uncertainty for NEE_VUT_USTAR50, from measured only data"*. It is estimated by *"RANDUNC Method 1 (direct SD method)"* or *"Method 2 (median SD method)"*, in µmol m⁻² s⁻¹, and combined in quadrature into the joint uncertainty. So a larger σ means a larger random error.
- **Scaling with flux size:** in the data, σ rises with |NEE|. Median σ from the lowest to the highest |NEE| quintile:
  - DE-Hai 0.78 → 3.27 (correlation 0.85);
  - IT-Lav 1.08 → 4.59 (0.84);
  - CH-Lae 3.62 → 5.81 (0.36).
- **Consequence:** the σ² weight therefore acted mainly as a flux-magnitude weight, emphasising daytime and summer peaks, which dominate the domain totals and the tower MAE. It was not what the paper describes, and it was not uncertainty weighting in any intended sense.

## Calibration V25
Code: `VPRM_tools/main_tune_VPRM.py`. Its defaults are now V25; the old behaviour is still available explicitly, except for σ.

| Option | V25 (default) | V24 |
|---|---|---|
| `--weighting` | `inverse_norm`: w_t = 1 − (σ_t − min σ)/(max σ − min σ), min/max over the half-hours of the site-year entering the fit; 80 % fallback w = 1; NaN σ → w = 0; w inside the square as in Eq. (A1) | σ_t (**removed** from the code) |
| `--partitioning` | `NT`: GPP_NT/RECO_NT, negative GPP_NT clipped to 0 (as on branch `revision2-NT-V25`, 9deef5b) | `DT` |
| `--topt_set` | `sitemean` (16.20 / 23.80 / 19.60 / 18.75) | `v24` (16.42 / 23.94 / 19.60 / 18.56) |
| `--seed` | 42 | unseeded (`-1`) |
| class values | mean of per-site means of PAR0, λ, α, β after R²(NEE) > 0 | median over site-years |

**Checks:**
- **The removed σ path:** `inverse_norm` and `none` are identical to the version the V25 fits ran with (600 random cases).
- **Defaults:** a fit without options reproduces `diff_evo_V25` exactly (IT-PT1, max |Δ| = 0).
- **Members:** with the seed, α and β of the members are identical to the central fit (|Δ| = 0).

### Central ALPS parameters, V24 (median, published) → V25 (mean of site means)

| Class (sites / site-years) | T_opt | PAR0 | λ | α | β |
|---|---|---|---|---|---|
| ENF (5 / 36) | 16.42 → 16.20 | 184.5 → 209.5 | 0.501 → 0.462 | 0.175 → 0.208 | 1.705 → 0.896 |
| DBF (4 / 24) | 23.94 → 23.80 | 181.5 → 274.3 | 0.373 → 0.282 | 0.235 → 0.215 | 0.887 → 0.853 |
| MF (1 / 10) | 19.60 → 19.60 | 228.6 → 221.4 | 0.266 → 0.259 | 0.202 → 0.153 | 2.734 → 1.969 |
| GRA (6 / 47) | 18.56 → 18.75 | 245.5 → 242.4 | 0.836 → 0.913 | 0.390 → 0.403 | 1.477 → 1.386 |
| CRO (3 / 23) | 22.00 → 22.00 | 364.3 → 390.6 | 0.228 → 0.236 | 0.234 → 0.227 | 1.048 → 0.776 |

- **Screening:** 140 of 140 site-years pass R²(NEE) > 0 (V24: 139).
- **Median unweighted NNSE over site-years**, V24 → V25:
  - GPP 0.848 → 0.824;
  - R_eco 0.639 → 0.752;
  - NEE 0.747 → 0.758.
  - GPP and R_eco are evaluated against DT (V24) and NT (V25), so only NEE compares like with like.
- **DBF PAR0 +51 % comes mostly from the aggregation rule.** The V25 median would be 169. The four DBF sites range from 151 (DE-Hai) to 437 (IT-PT1), and the short records (IT-Isp 2 years, IT-PT1 3 years) weigh as much as DE-Hai's 13 years.
- **SITE** (`vprm_params_site_V25.csv`): IT-Lav β = 0.010 is the lower bound of the fit.

## Effect on the fluxes of the paper (Table 2 conventions)
Setup: 12 clear and 12 cloudy days, area of analysis std_topo > 200 m, seasonal means of the diurnal cycle. Units are µmol m⁻² s⁻¹. Δpar = DEFAULT − set at 1 km, in % of DEFAULT; Δres in % of the 1 km value of the same set.

**Reproduction check:** the V24 column reproduces Table 2 exactly (3.42 / 2.23 / −1.20, 3.26 / 2.05 / −1.20, 3.03 / 2.04 / −0.99).

| Sample | Var | ALPS 1 km, V24 → V25 | Δpar 1 km, V24 → V25 | Δres 9 km | Δres 54 km |
|---|---|---|---|---|---|
| Clear | GPP | 4.33 → 4.46 | −1.60 (58 %) → −1.73 (63 %) | −0.15 → −0.15 | −0.26 → −0.25 |
| Clear | R_eco | 2.60 → 2.28 | −1.20 (86 %) → −0.88 (63 %) | −0.25 → −0.24 | −0.27 → −0.26 |
| Clear | NEE | −1.73 → −2.19 | +0.39 (29 %) → +0.84 (63 %) | −0.10 → −0.09 | −0.01 → −0.00 |
| Cloudy | GPP | 2.52 → 2.57 | −0.92 (58 %) → −0.98 (61 %) | −0.19 → −0.19 | −0.53 → −0.54 |
| Cloudy | R_eco | 1.86 → 1.55 | −0.90 (95 %) → −0.59 (62 %) | −0.11 → −0.10 | −0.11 → −0.10 |
| Cloudy | NEE | −0.66 → −1.03 | +0.02 (3 %) → +0.39 (61 %) | +0.08 → +0.10 | +0.42 → +0.45 |
| 24 days | GPP | 3.42 → 3.52 | −1.26 (58 %) → −1.35 (62 %) | −0.17 → −0.17 | −0.40 → −0.40 |
| 24 days | R_eco | 2.23 → 1.91 | −1.05 (90 %) → −0.74 (63 %) | −0.18 → −0.17 | −0.19 → −0.18 |
| 24 days | NEE | −1.20 → −1.61 | +0.21 (21 %) → +0.62 (62 %) | −0.01 → +0.00 | +0.20 → +0.22 |

**What follows for the paper:**
- **Level shift, same resolution effect:** all three resolutions shift by about the same amount, so Δres changes by at most 0.02.
- **NEE at 54 km (24 days):** the parameter effect is +0.53 (62 %), against Δres +0.22 (14 %). V24 had +0.13 against +0.20, which made "comparable at 54 km" true; it no longer is.
- **Cloudy days:** Δpar NEE grows from 3 % to 61 %. At 9 km the parameter effect now exceeds the resolution effect; at 54 km the resolution effect is still slightly larger (+0.45 against +0.39).
- **By season,** V25 − V24 at 1 km:
  - R_eco −28 % (DJF), −18 % (MAM), −9 % (JJA), −14 % (SON);
  - GPP +0.3 to +2.9 %.

### Class decomposition of V25 − V24 (24 days, 1 km)
Method: one-at-a-time swaps of a class's parameter row. The swaps add up exactly (closure 2·10⁻⁷).

| | Total | ENF | DBF | MF | GRA | CRO | of which T_opt |
|---|---|---|---|---|---|---|---|
| GPP | +0.092 | +0.014 | +0.001 | −0.019 | +0.076 | +0.021 | +0.003 |
| R_eco | −0.318 | −0.147 | −0.019 | −0.129 | −0.002 | −0.021 | 0 |
| NEE | −0.411 | −0.161 | −0.020 | −0.110 | −0.078 | −0.042 | −0.003 |

- **R_eco** falls through the base respiration β of ENF and MF. In winter (DJF), R_eco falls by −0.28 while GPP is zero.
- **MF** rests on a single site (CH-Lae), yet carries 41 % of the R_eco change.
- **GPP** rises through the grassland λ (+9 %), mostly in summer.
- **T_opt** contributes practically nothing.
- **Δres** changes by at most 0.02 in any class.

### Towers (Table 1: five d03 sites, 1 km, MB (MAE), mean)

| | GPP | R_eco | NEE |
|---|---|---|---|
| SITE V24 → V25 | −0.21 (2.40) → −0.19 (2.33) | −0.48 (1.65) → −0.66 (1.18) | −0.31 (3.19) → −0.52 (2.99) |
| ALPS V24 → V25 | +1.43 (3.32) → +1.67 (3.52) | −0.38 (1.82) → −0.76 (1.70) | −1.86 (4.41) → −2.48 (4.55) |
| DEFAULT (unchanged) | −1.56 (2.68) | −1.78 (2.42) | −0.27 (3.37) |

- **SITE V25** has the smallest MAE for all three fluxes. Its R_eco MAE improves at four of five towers (IT-Lav 1.04 → 0.36).
- **ALPS V25** overestimates GPP more than DEFAULT underestimates it (+1.67 against −1.56).
- **Part of the R_eco improvement is expected:** the tower data are NT products, and V25 now fits NT.

### T_opt percentile members (V25, PAR0/λ re-fitted at each T_opt)
**24-day NEE relative to the central set:**

| Member | p10 | p25 | p75 | p90 |
|---|---|---|---|---|
| NEE, 1 km | −0.13 | −0.08 | +0.08 | +0.13 |

- Δres NEE at 54 km is +0.21…+0.23 for every member.
- The round-3 V24 re-fit gave almost the same (p25 −0.08, p75 +0.03). The large spread in the round-2 text (p25 +0.29, p75 −0.52) came from the ranked, not re-fitted, members.

**Tower MB, ALPS channel:**

| Member | p10 | p25 | central | p75 | p90 |
|---|---|---|---|---|---|
| GPP | +1.92 | +1.84 | +1.67 | +1.54 | +1.42 |
| NEE | −2.73 | −2.64 | −2.48 | −2.35 | −2.23 |

So a **lower** T_opt (p25) **increases** the bias, and the paper's suggestion to use p25 as a correction no longer holds.

## NT against DT partitioning (V25 against V25_DT)
**Setup:** V25 was fitted a second time against DT instead of NT, everything else identical:
- weighting Eq. A3, site-mean T_opt and aggregation, seed 42;
- tags `diff_evo_V25_DT` and `diff_evo_V25_DT_SITE`;
- table `vprm_params_V25_DT.csv`, recompute tag `V25_DT`.

**Outputs:**
- `diag_round3_V25_domain.py V25_DT V25 NTvsDT` → `csv/diag_round3_NTvsDT_{domain,towers}.csv`;
- data comparison `VPRM_tools/diag_round3_nt_dt.py` → `VPRM_tools/csv_diag/diag_round3_nt_dt.csv`.

### FLUXNET documentation (fluxnet.org: FULLSET page, data-processing page Sect. 5, Quick Start guide)
- **NT** (Reichstein et al. 2005): *"the nighttime data are used to parameterize a respiration model that is then applied to the whole dataset to estimate RECO. GPP is then calculated as difference between RECO and NEE."* So NEE = RECO − GPP holds exactly.
- **DT** (Lasslop et al. 2010): daytime data parameterize *"a model where NEE is function of both GPP and RECO"*. The output need not add up to the measured NEE.
- **Recommendation:** FLUXNET gives no general preference: *"Without a context in which they are being used, it is impossible to give a-priori preference to one or the other"*. It suggests using both and treating their difference as uncertainty.

### The data at the 19 calibration sites (fit screening: QC ≤ 1, MODIS period)
| Class | GPP NT/DT (day) | R_eco NT/DT | R_eco NT/DT in DJF | measured night NEE / R_eco, NT · DT |
|---|---|---|---|---|
| ENF (5) | 0.97 | 0.85 | 0.62 | 0.89 · 0.78 |
| MF (1) | 0.93 | 0.75 | 0.72 | 0.87 · 0.69 |
| DBF (4) | 0.98 | 0.95 | 0.97 | 0.99 · 0.94 |
| GRA (6) | 1.05 | 1.12 | 1.01 | 1.00 · 1.13 |
| CRO (3) | 1.01 | 1.03 | 0.89 | 1.02 · 1.03 |

- **Overall:** averaged over all sites, NT ≈ DT (GPP 1.00, R_eco 0.98).
- **Individual sites:** they differ strongly. IT-Lav R_eco NT/DT = 0.46 (measured night NEE 0.61, NT 0.89, DT 2.10); AT-Neu 1.60.
- **NT is closer to the nighttime NEE:** NT R_eco stays nearer the measured nighttime NEE (0.87–1.02) than DT (0.69–1.13).
- **Closure:** RECO − GPP − NEE is exactly 0 for NT, and 0.8–3.6 µmol m⁻² s⁻¹ per half-hour for DT. This is relevant here because σ and the R²(NEE) screening refer to that NEE.
- **Negative values:** 13 % of the daytime GPP_NT values are negative. V25 sets them to 0.

### Effect on the parameters (mean of site means)
- **β:** DT → NT lowers it for ENF (1.36 → 0.90), MF (2.57 → 1.97), DBF (1.08 → 0.85) and CRO (0.95 → 0.78), and raises it slightly for GRA (1.31 → 1.39).
- **PAR0 / λ:** shifts of up to about 13 % (DBF PAR0 242 → 274, GRA λ 0.873 → 0.913).
- **α:** changes by ≤ 0.04.
- **Fit quality:** with DT targets the median unweighted NNSE is GPP 0.850 / R_eco 0.657 / NEE 0.756; with NT it is 0.824 / 0.752 / 0.758. NEE, the only common target, is practically equal.

### Stepwise decomposition V24 → V25 (24 days, clear + cloudy, 1 km, domain mean)
| Step | GPP | R_eco | NEE |
|---|---|---|---|
| Aggregation median → mean of site means (V24 fits, `alps_sitemean`) | +0.108 | −0.005 | −0.112 |
| Weighting σ → Eq. A3, plus T_opt (±0.003) and seed (DT targets) | −0.127 | −0.176 | −0.049 |
| Partitioning DT → NT | +0.112 | −0.137 | −0.249 |
| **Total V24 → V25** | **+0.092** | **−0.318** | **−0.411** |

- **The weighting correction** lowers both components (about −4 % GPP and −8 % R_eco), so NEE barely moves.
- **NT** raises GPP and lowers R_eco, and gives more than half of the NEE change.
- **Δpar NEE** at 1 km goes +0.21 (V24) → +0.37 (V25_DT) → +0.62 (V25).
- **At 54 km**, the parameter effect is +0.31 for V25_DT and +0.53 for V25, against Δres +0.19 and +0.22. So the parameter effect already dominates at 54 km without NT. Δres changes by at most 0.03 with NT.

### Towers (five d03 sites, 1 km, MB (MAE))
| | GPP | R_eco | NEE |
|---|---|---|---|
| ALPS V25_DT | +1.38 (3.30) | −0.66 (1.87) | −2.09 (4.43) |
| ALPS V25 (NT) | +1.67 (3.52) | −0.76 (1.70) | −2.48 (4.55) |
| SITE V25_DT | −0.28 (2.33) | −0.56 (1.74) | −0.32 (3.23) |
| SITE V25 (NT) | −0.19 (2.33) | −0.66 (1.18) | −0.52 (2.99) |

- **NT improves R_eco at the towers** for both sets (MAE −9 % ALPS, −32 % SITE), and SITE also in NEE.
- **For ALPS, NT worsens GPP and NEE**, because the higher GPP adds to the existing overestimation.
- **The tower observations are NT products.** The R_eco improvement is therefore partly a consistency effect.

## For the response to the referee
> We thank the referee for prompting a check of the calibration code. The weighted NNSE had been implemented with the residuals multiplied by the random uncertainty σ_t itself instead of the normalized weight of Eq. (S…), so that the largest, most uncertain fluxes received the largest weight. We corrected the weighting, fitted against the nighttime-partitioned FLUXNET fluxes as stated in the manuscript (the code had used the daytime partitioning), and aggregated all class parameters as the mean of the per-site means, consistent with T_opt. The corrected calibration lowers the 24-day domain R_eco by 14 %, mainly through a lower base respiration of evergreen and mixed forest, and raises GPP by 3 %, mainly through a higher light-use efficiency of grassland; the resolution effect is unchanged (Δres NEE at 54 km +0.22 against +0.20 µmol m⁻² s⁻¹), whereas the parameter effect on NEE triples (+0.62 against +0.21 µmol m⁻² s⁻¹).

## Files and tags (all new or uncommitted)
**Fits** (`$SCRATCH/DATA/Fluxnet2015/Alps/FLX_*/`):
- `*_optimized_params_old_diff_evo_V25_42.xlsx` (central);
- `…_V25_p{10,25,75,90}_42.xlsx` (members);
- `…_V25_SITE_42.xlsx` (5 towers);
- plus the per-site-year figures.
- Test tag: `diff_evo_V25_defaultcheck` (IT-PT1).

**Tuning code** (`VPRM_tools/`):
- `main_tune_VPRM.py` (σ removed, V25 defaults, `--partitioning`/`--seed`/`--topt_set`, overwrite guard);
- `plots_for_VPRM.py` (legend written once);
- `submit_jobs_tune_VPRM.sh` (tag `diff_evo_V25`);
- `submit_jobs_tune_VPRM_weighting.sh`;
- `derive_topt_members_V25.py` → `topt_percentiles_V25.csv`;
- `diag_round3_randunc_fallback.py`, `diag_round3_weighting_params.py` → `csv_diag/`.

**Parameter tables** (`WRF_VPRM_post/`):
- `build_param_csv_V25.py` → `vprm_params_V25.csv`, `diag_round3_V25_params.csv`;
- `build_member_param_csvs_V25.py` → `vprm_params_V25_p{10,25,75,90}.csv`, `../VPRM_tools/param_percentiles_V25.csv`;
- `build_site_param_csv.py` (`--tag/--ref/--out`) → `vprm_params_site_V25.csv`;
- `build_param_csv_V25_swaps.py` → `vprm_params_V25swap_*.csv`.

**Offline fluxes:**
- `$SCRATCH/DATA/VPRM_recalc/vprm_recalc_{V25,V25_pXX,V25swap_*}_{1,9,54}km{,_cloudy}`;
- extracted series `csv/*recalc_V25*`.
- `extract_SITE_timeseries.py` reads `VPRM_SITE_PARAMS`.

**Evaluation:**
- `diag_round3_V25_domain.py` → `csv/diag_round3_V25_{domain,towers}.csv`;
- `diag_round3_V25_decompose.py` → `csv/diag_round3_V25_decompose.csv`;
- `diag_round3_topt_origin.py` → `csv/diag_round3_topt_origin_*.csv`.

**Paper switch:**
- **Figure scripts:** `Fig3a`, `Fig3b`, `topt_box`, `Fig4`, `Fig5_6`, `Fig8`, `Fig9`, `Fig10`, `Fig11` and `ship_tables` now point to V25.
  - Fig5_6 got the negative-zero fix from 2c335f5.
  - `Table_par_members` heads are now `$\Delta_\text{par}^{s}$, 1~km / 54~km`.
- **Outputs:** in `WRF_VPRM_post/plots_V25/` (+ `plots_final/`, all ship checks passed).
- **V24 state:** backed up in `/scratch/c7071034/backup_paper_switch_V25_20261129/`.

**Handoff to the manuscript:** `/scratch/c7071034/DATA/paper_V25_handoff/` (+ `.tar.gz`), containing `PROMPT_local_paper_V25.md`, `plots_final/` and `tables_csv/`.

**Jobs and logs:** `WRF_VPRM_post/logs_V25/` (all job ids in `chain_jobids.txt`). Backups of the edited scripts are in `/scratch/c7071034/diag_topt_origin_20261129/backup/`.

## Open
- **WRF-P online sample day with V25:**
  - Channels 9–13 and the T_opt of channel 11 are written (`WRF_VPRM_post/wrfp_blocks_V25.py`, check PASS) in `/scratch/c7071034/WRF_V25`, branch `WRF-P-V25` (uncommitted).
  - Compile → 54 km → 27/9/3 km via `/scratch/c7071034/RUN_V25_sampleday/run_chain.sh`, then `check_sampleday_V25.py`.
  - Until then, the supplement statement that the online run reproduces the offline result refers to V24.
- **Commits (G4):** analysis repo and WRF-P branch, after your confirmation.
- **Documentation:** `CLAUDE.md` still lists the V24 T_opt values (16.4 / 23.9 / 18.6).
