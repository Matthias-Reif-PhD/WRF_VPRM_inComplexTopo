"""
diag_round3_nt_dt.py (round 3, read-only on the data)
NT (Reichstein et al. 2005) vs DT (Lasslop et al. 2010) partitioning of FLUXNET2015
NEE_VUT_USTAR50 at the 19 calibration sites, on the data that enter the fits of
main_tune_VPRM.py: -9999 -> NaN, NEE QC <= 1, MODIS period; GPP = 0 at night (SW_IN_F == 0).
Per site and per class: mean GPP_NT/GPP_DT (day), RECO_NT/RECO_DT (night, day, all),
seasonal R_eco ratios, share of negative GPP_NT in daytime, and the closure
RECO - GPP - NEE for both methods.
Writes VPRM_tools/csv_diag/diag_round3_nt_dt.csv (new file).
"""
import os, glob
import numpy as np, pandas as pd
from pathlib import Path
from dotenv import load_dotenv
HERE = Path(__file__).resolve().parent
load_dotenv(HERE.parent / ".env")
B = os.path.join(os.getenv("SCRATCH_PATH"), "DATA/Fluxnet2015/Alps/")
OUT = HERE / "csv_diag" / "diag_round3_nt_dt.csv"
if OUT.exists():
    raise SystemExit(f"{OUT} exists -- not overwriting")
info = pd.read_csv(B + "site_info_all_FLUXNET2015.csv")
C = ["TIMESTAMP_START", "NIGHT", "SW_IN_F", "NEE_VUT_USTAR50", "NEE_VUT_USTAR50_QC",
     "GPP_NT_VUT_USTAR50", "GPP_DT_VUT_USTAR50", "RECO_NT_VUT_USTAR50", "RECO_DT_VUT_USTAR50"]
SEAS = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA",
        9: "SON", 10: "SON", 11: "SON"}
rows = []
for folder in sorted(glob.glob(B + "FLX_*")):
    site = os.path.basename(folder).split("_")[1]
    pft = info.loc[info.site == site, "pft"].iloc[0]
    pft = {"EBF": "DBF", "OSH": "SHB"}.get(pft, pft)
    f = glob.glob(folder + "/*_FULLSET_HH_*.csv")[0]
    d = pd.read_csv(f, usecols=C).replace(-9999, np.nan)
    d["t"] = pd.to_datetime(d.TIMESTAMP_START.astype(str), format="%Y%m%d%H%M")
    evi = glob.glob(folder + "/*_MOD13Q1_250m_16_days_EVI_*.xlsx")
    if evi:
        cd = pd.to_datetime(pd.read_excel(evi[0])["calendar_date"])
        d = d[(d.t >= cd.min()) & (d.t <= cd.max())]
    d = d[d.NEE_VUT_USTAR50_QC <= 1].copy()
    day = d.NIGHT == 0
    r = {"site": site, "PFT": pft, "n": len(d)}
    r["GPP_NT_day"] = d.loc[day, "GPP_NT_VUT_USTAR50"].mean()
    r["GPP_DT_day"] = d.loc[day, "GPP_DT_VUT_USTAR50"].mean()
    r["GPP_NT_neg_share_day"] = float((d.loc[day, "GPP_NT_VUT_USTAR50"] < 0).mean())
    r["GPP_DT_neg_share_day"] = float((d.loc[day, "GPP_DT_VUT_USTAR50"] < 0).mean())
    for lab, m in (("night", ~day), ("day", day), ("all", d.index == d.index)):
        r[f"RECO_NT_{lab}"] = d.loc[m, "RECO_NT_VUT_USTAR50"].mean()
        r[f"RECO_DT_{lab}"] = d.loc[m, "RECO_DT_VUT_USTAR50"].mean()
    r["NEE_night_measured"] = d.loc[~day, "NEE_VUT_USTAR50"].mean()
    for s in ("DJF", "MAM", "JJA", "SON"):
        m = d.t.dt.month.map(SEAS) == s
        r[f"RECO_NT_{s}"] = d.loc[m, "RECO_NT_VUT_USTAR50"].mean()
        r[f"RECO_DT_{s}"] = d.loc[m, "RECO_DT_VUT_USTAR50"].mean()
    for k in ("NT", "DT"):
        res = d[f"RECO_{k}_VUT_USTAR50"] - d[f"GPP_{k}_VUT_USTAR50"] - d.NEE_VUT_USTAR50
        r[f"closure_{k}_mean_abs"] = float(res.abs().mean())
    rows.append(r)
    print(site, pft, flush=True)
R = pd.DataFrame(rows)
R.to_csv(OUT, index=False)
pd.set_option("display.width", 250)
R["GPP_ratio"] = R.GPP_NT_day / R.GPP_DT_day
for lab in ("night", "day", "all", "DJF", "MAM", "JJA", "SON"):
    R[f"RECO_ratio_{lab}"] = R[f"RECO_NT_{lab}"] / R[f"RECO_DT_{lab}"]
show = ["site", "PFT", "GPP_NT_day", "GPP_DT_day", "GPP_ratio", "GPP_NT_neg_share_day", "RECO_NT_all",
        "RECO_DT_all", "RECO_ratio_all", "RECO_ratio_night", "RECO_ratio_day", "NEE_night_measured",
        "RECO_NT_night", "RECO_DT_night", "closure_NT_mean_abs", "closure_DT_mean_abs"]
print(R[show].round(3).to_string(index=False))
num = [c for c in R.columns if c not in ("site", "PFT", "n")]
print("\nper class: mean of site values")
print(R.groupby("PFT")[["GPP_ratio", "RECO_ratio_all", "RECO_ratio_night", "RECO_ratio_day",
                         "RECO_ratio_DJF", "RECO_ratio_MAM", "RECO_ratio_JJA", "RECO_ratio_SON",
                         "GPP_NT_neg_share_day"]].mean().round(3))
print("\nall sites, mean:", R[["GPP_ratio", "RECO_ratio_all", "RECO_ratio_night", "RECO_ratio_day"]].mean().round(3).to_dict())
