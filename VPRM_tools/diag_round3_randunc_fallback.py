"""
diag_round3_randunc_fallback.py -- round-3 check (Part B, Phase 1, step 3 of
PROMPT_cluster_Topt_origin_weighting_check.md), read-only.

For every site-year of the V24 fit (diff_evo_V24_SW_05, maxiter 42), how much of the
data entering the two objective functions of main_tune_VPRM.py has a finite random
uncertainty sigma_t = NEE_VUT_USTAR50_RANDUNC?

calculate_NNSE_randunc() sets all weights to 1 if fewer than 80 % of the masked
half-hours have a finite sigma (fallback). Above 80 %, half-hours with NaN sigma drop
out of both sums silently (pandas Series.sum skips NaN), i.e. they get weight 0.

The data preparation follows main_tune_VPRM.py: -9999 -> NaN, SW_IN_F < 0 -> 0,
GPP = 0 where SW_IN_F == 0, GPP < 0 -> NaN, NEE/GPP/RECO -> NaN where NEE QC > 1,
rows restricted to the MODIS period (inner join with the interpolated MODIS series).
Masks: GPP objective ~isnan(GPP_DT_VUT_USTAR50), R_eco objective ~isnan(RECO_DT_VUT_USTAR50).

Writes VPRM_tools/csv_diag/diag_round3_randunc_fallback.csv (new file).
"""
import os, glob
import numpy as np, pandas as pd
from dotenv import load_dotenv
from pathlib import Path

HERE = Path(__file__).resolve().parent
load_dotenv(HERE.parent / ".env")
base = os.path.join(os.getenv("SCRATCH_PATH"), "DATA/Fluxnet2015/Alps/")
OUT = HERE / "csv_diag" / "diag_round3_randunc_fallback.csv"
if OUT.exists():
    raise SystemExit(f"{OUT} exists -- not overwriting")
OUT.parent.mkdir(exist_ok=True)

TAG = "old_diff_evo_V24_SW_05_42.xlsx"
gpp, reco, nee = "GPP_DT_VUT_USTAR50", "RECO_DT_VUT_USTAR50", "NEE_VUT_USTAR50"
qc, sig, sw = "NEE_VUT_USTAR50_QC", "NEE_VUT_USTAR50_RANDUNC", "SW_IN_F"

rows = []
for folder in sorted(os.listdir(base)):
    if not folder.startswith("FLX_"):
        continue
    xl = glob.glob(os.path.join(base, folder, f"*_{TAG}"))
    if not xl:
        print("no V24 output in", folder); continue
    fitted = pd.read_excel(xl[0])[["site_ID", "PFT", "Year", "R2_NEE"]]
    fb = "_".join(folder.split("_")[0:4]); yrs = "_".join(folder.split("_")[4:6])
    df = pd.read_csv(os.path.join(base, folder, f"{fb}_HH_{yrs}.csv"),
                     usecols=["TIMESTAMP_START", sw, gpp, reco, nee, qc, sig])
    df["TIMESTAMP_START"] = pd.to_datetime(df["TIMESTAMP_START"].astype(str), format="%Y%m%d%H%M")
    for c in [sw, gpp, reco, nee, qc, sig]:
        df.loc[df[c] == -9999, c] = np.nan
    df.loc[df[sw] < 0, sw] = 0
    df.loc[df[sw] == 0, gpp] = 0
    df.loc[df[gpp] < 0, gpp] = np.nan
    for c in (nee, gpp, reco):
        df.loc[df[qc] > 1, c] = np.nan
    evi = glob.glob(os.path.join(base, folder, "*_MOD13Q1_250m_16_days_EVI_*.xlsx"))
    if evi:
        d = pd.to_datetime(pd.read_excel(evi[0])["calendar_date"])
        df = df[(df.TIMESTAMP_START >= d.min()) & (df.TIMESTAMP_START <= d.max())]
    for _, f in fitted.iterrows():
        dy = df[df.TIMESTAMP_START.dt.year == int(f.Year)]
        r = {"site": f.site_ID, "PFT": f.PFT, "year": int(f.Year), "R2_NEE": f.R2_NEE,
             "n_halfhours": len(dy), "sigma_finite_all": float(np.isfinite(dy[sig]).mean())}
        for name, col in (("GPP", gpp), ("Reco", reco)):
            m = dy[col].notna()
            frac = float(np.isfinite(dy.loc[m, sig]).mean()) if m.any() else np.nan
            r[f"n_mask_{name}"] = int(m.sum())
            r[f"sigma_finite_{name}"] = frac
            r[f"fallback_{name}"] = bool(frac < 0.8)
        rows.append(r)
    print("done", folder, len(fitted), flush=True)

R = pd.DataFrame(rows)
R.to_csv(OUT, index=False)
pd.set_option("display.width", 200)


def summary(d, label):
    print(f"\n== {label}: {len(d)} site-years, {d.site.nunique()} sites")
    for name in ("GPP", "Reco"):
        fbk = d[f"fallback_{name}"]
        ok = d[~fbk][f"sigma_finite_{name}"]
        print(f"  {name:4s}: fallback (w = 1) in {fbk.sum()} site-years; weighted in {len(ok)}, "
              f"share of masked half-hours with finite sigma: median {ok.median():.3f}, "
              f"min {ok.min():.3f} (the rest get weight 0)")
    print("  fallback site-years:", d[d.fallback_GPP | d.fallback_Reco][["site", "year", "sigma_finite_GPP", "sigma_finite_Reco"]]
          .round(3).to_string(index=False) if (d.fallback_GPP | d.fallback_Reco).any() else "none")


summary(R, "all V24 site-years")
summary(R[R.R2_NEE > 0], "ALPS screening R2(NEE) > 0")
print("\nper PFT (all):")
print(R.groupby("PFT").agg(n=("year", "size"), fb_GPP=("fallback_GPP", "sum"), fb_Reco=("fallback_Reco", "sum"),
                           med_GPP=("sigma_finite_GPP", "median"), med_Reco=("sigma_finite_Reco", "median")).round(3))
