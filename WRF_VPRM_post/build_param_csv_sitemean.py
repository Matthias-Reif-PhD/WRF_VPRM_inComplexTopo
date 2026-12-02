"""
build_param_csv_sitemean.py (round 3, R-8c)
Alternative ALPS table in which PAR0, lambda, alpha and beta are aggregated like T_opt:
mean over the per-site means of each class, instead of the median over all site-years.
T_opt, t_min/t_max and the classes that are not fitted (SHB, SAV) stay as in
vprm_params_topt_p50.csv. Same central V24 site-year fits and R2(NEE) > 0 screening as
ALPS (Fig3b script). As a check, the pooled medians are recomputed and must reproduce
vprm_params_topt_p50.csv.
Output: vprm_params_alps_sitemean.csv (tag alps_sitemean for recompute_vprm_fluxes.py)
"""
import glob, os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FLX = os.path.join(os.getenv("SCRATCH_PATH", "/scratch/c7071034"), "DATA/Fluxnet2015/Alps")
fs = sorted(glob.glob(os.path.join(FLX, "FLX_*", "*_optimized_params_old_diff_evo_V24_SW_05_42.xlsx")))
d = pd.concat([pd.read_excel(f) for f in fs], ignore_index=True)
n_all = len(d)
d = d[d.R2_NEE > 0]
print(f"{len(fs)} files, {n_all} site-years, {len(d)} after R2(NEE) > 0")

P = ["PAR0", "lambd", "alpha", "beta"]
med = d.groupby("PFT")[P].median()
site = d.groupby(["PFT", "site_ID"])[P].mean()
sm = site.groupby("PFT").mean()
nsite = site.groupby("PFT").size()
nyear = d.groupby("PFT").size()

ref = pd.read_csv(os.path.join(HERE, "vprm_params_topt_p50.csv"), comment="#")
COLS = {"PAR0": "par0", "lambd": "lambda", "alpha": "alpha", "beta": "beta"}
out = ref.copy()
rows = []
for pft in sm.index:
    if pft not in set(ref.pft):
        print("skip class not in table:", pft)
        continue
    i = ref.index[ref.pft == pft][0]
    for p, c in COLS.items():
        assert abs(med.loc[pft, p] - ref.loc[i, c]) < 1e-3, (pft, p, med.loc[pft, p], ref.loc[i, c])
        out.loc[i, c] = round(float(sm.loc[pft, p]), 4)
        rows.append({"PFT": pft, "param": c, "median_siteyears": float(ref.loc[i, c]),
                     "mean_sitemeans": round(float(sm.loc[pft, p]), 4),
                     "change_pct": round(100 * (sm.loc[pft, p] / ref.loc[i, c] - 1), 1),
                     "n_sites": int(nsite[pft]), "n_siteyears": int(nyear[pft])})

p = os.path.join(HERE, "vprm_params_alps_sitemean.csv")
out.to_csv(p, index=False)
cmp_ = pd.DataFrame(rows)
cmp_.to_csv(os.path.join(HERE, "diag_round3_sitemean_params.csv"), index=False)
print("median reproduction check passed")
print(cmp_.to_string(index=False))
print("\nper-site means\n", site.round(4).to_string())
print("\nwrote", p)
