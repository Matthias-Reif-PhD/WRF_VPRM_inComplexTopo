"""
build_param_csv_V25.py (round 3)
Central ALPS table of a V25 calibration, by default V25_DT (tag diff_evo_V25_DT of
VPRM_tools/main_tune_VPRM.py, the paper calibration): DT partitioning, inverse_norm NNSE
weight (Eq. A3), fixed seed, class T_opt = mean of the per-site means of topt_raw_persiteyear.csv (ENF 16.20, DBF 23.80, MF 19.60, GRA 18.75).
PAR0, lambda, alpha and beta are aggregated like T_opt: mean of the per-site means of
each class, after the ALPS screening R2(NEE) > 0. SHB, SAV (WET) and t_min/t_max stay as
in vprm_params_topt_p50.csv; CRO T_opt stays 22 (crop cut).
Output (new files, never overwritten): vprm_params_<label>.csv (tag for
recompute_vprm_fluxes.py) and diag_round3_<label>_params.csv (against the V24 ALPS table).
python build_param_csv_V25.py diff_evo_V25 V25 builds the NT variant V25 (not adopted).
"""
import glob, os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FLX = os.path.join(os.getenv("SCRATCH_PATH", "/scratch/c7071034"), "DATA/Fluxnet2015/Alps")
# optional: python build_param_csv_V25.py <fit tag> <label>, e.g. diff_evo_V25 V25 (NT variant)
FIT_TAG, LABEL = (sys.argv[1], sys.argv[2]) if len(sys.argv) == 3 else ("diff_evo_V25_DT", "V25_DT")
OUT = os.path.join(HERE, f"vprm_params_{LABEL}.csv")
OUT_CMP = os.path.join(HERE, f"diag_round3_{LABEL}_params.csv")
for p in (OUT, OUT_CMP):
    if os.path.exists(p):
        raise SystemExit(f"{p} exists -- not overwriting")

TOPT = {"ENF": 16.20, "DBF": 23.80, "MF": 19.60, "GRA": 18.75}
fs = sorted(glob.glob(os.path.join(FLX, "FLX_*", f"*_optimized_params_old_{FIT_TAG}_42.xlsx")))
if len(fs) != 19:
    raise SystemExit(f"expected 19 {FIT_TAG} site files, found {len(fs)}")
d = pd.concat([pd.read_excel(f) for f in fs], ignore_index=True)
n_all = len(d)
d = d[d.R2_NEE > 0]
print(f"{len(fs)} files, {n_all} site-years, {len(d)} after R2(NEE) > 0")
for pft, t in TOPT.items():  # the fits must have used the site-mean T_opt
    got = d.loc[d.PFT == pft, "Topt"].round(2).unique()
    assert list(got) == [t], (pft, got)

P = ["PAR0", "lambd", "alpha", "beta"]
site = d.groupby(["PFT", "site_ID"])[P].mean()
sm = site.groupby("PFT").mean()
med = d.groupby("PFT")[P].median()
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
    if pft in TOPT:
        out.loc[i, "t_opt"] = TOPT[pft]
    for p, c in COLS.items():
        out.loc[i, c] = round(float(sm.loc[pft, p]), 4)
        rows.append({"PFT": pft, "param": c, "ALPS_published": float(ref.loc[i, c]),
                     "V25_sitemean": round(float(sm.loc[pft, p]), 4),
                     "change_pct": round(100 * (sm.loc[pft, p] / ref.loc[i, c] - 1), 1),
                     "V25_median_siteyears": round(float(med.loc[pft, p]), 4),
                     "n_sites": int(nsite[pft]), "n_siteyears": int(nyear[pft])})
    rows.append({"PFT": pft, "param": "t_opt", "ALPS_published": float(ref.loc[i, "t_opt"]),
                 "V25_sitemean": float(out.loc[i, "t_opt"]),
                 "change_pct": round(100 * (out.loc[i, "t_opt"] / ref.loc[i, "t_opt"] - 1), 1),
                 "V25_median_siteyears": float("nan"),
                 "n_sites": int(nsite[pft]), "n_siteyears": int(nyear[pft])})

out.to_csv(OUT, index=False)
cmp_ = pd.DataFrame(rows)
cmp_.to_csv(OUT_CMP, index=False)
pd.set_option("display.width", 200)
print(cmp_.to_string(index=False))
print("\nper-site means\n", site.round(4).to_string())
print("\nwrote", OUT, "and", OUT_CMP)
