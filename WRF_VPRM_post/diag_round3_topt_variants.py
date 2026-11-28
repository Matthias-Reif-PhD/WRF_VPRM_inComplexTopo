"""
diag_round3_topt_variants.py -- round-3 check (R-8b): which variant of the
per-site-year T_opt fit of Fig3b_AppxG10_G11_Topt_tuneParam.py reproduces the
central T_opt of main_tune_VPRM.py (ENF 16.42, DBF 23.94, MF 19.60, GRA 18.56)?
The fit is copied from Fig3b (Gaussian with RMSE threshold, cubic fallback,
5-30 degC plausibility, CRO excluded); only the switches below vary.
"""
import os, itertools
import numpy as np, pandas as pd
from scipy.optimize import curve_fit, minimize
from dotenv import load_dotenv
from pathlib import Path
load_dotenv(Path(__file__).resolve().parents[1] / ".env")
SCRATCH_PATH = os.getenv("SCRATCH_PATH")
base_path = os.path.join(SCRATCH_PATH, "DATA/Fluxnet2015/Alps/")
site_info = pd.read_csv(os.path.join(base_path, "site_info_all_FLUXNET2015.csv"))
TARGET = {"ENF": 16.42, "DBF": 23.94, "MF": 19.60, "GRA": 18.56}

def gaussian(x, a, b, c): return a * np.exp(-((x - b) ** 2) / (2 * c**2))
def cubic(x, a, b, c, d): return a * x**3 + b * x**2 + c * x + d
def cubic_max(co, xr):
    a, b, c, d = co
    r = minimize(lambda x: -(a * x**3 + b * x**2 + c * x + d), np.mean(xr), bounds=[(xr.min(), xr.max())])
    return r.x[0]

def fit_year(df_year, rnd, site_name, year):
    df_year = df_year[df_year["TA_F"] >= 3].copy()
    df_year["TA_F_rounded"] = df_year["TA_F"].round(rnd)
    mv = df_year.groupby("TA_F_rounded").mean()
    col = "GPP_NT_VUT_USTAR50"
    thr = 1 if (site_name == "ENF_DE-Lbk" and year == 2012) else 2.0
    try:
        popt, _ = curve_fit(gaussian, mv.index, mv[col],
                            p0=[mv[col].max(), mv.index[np.argmax(mv[col].values)], 8.0], maxfev=10000)
        Topt = popt[1]
        rmse = np.sqrt(np.mean((mv[col] - gaussian(mv.index, *popt)) ** 2))
        if rmse > thr:
            raise RuntimeError
        if Topt == df_year["TA_F_rounded"].max():
            return None
    except RuntimeError:
        try:
            pp, _ = curve_fit(cubic, mv.index, mv[col], maxfev=10000)
            Topt = cubic_max(pp, mv.index)
        except RuntimeError:
            return None
    if Topt < 5 or Topt > 30:
        return None
    return float(Topt)

rows = []
data = {}
for folder in sorted(os.listdir(base_path)):
    if not folder.startswith("FLX_"):
        continue
    file_base = "_".join(folder.split("_")[0:4]); years = "_".join(folder.split("_")[4:6])
    fp = os.path.join(base_path, folder, f"{file_base}_HH_{years}.csv")
    site = folder.split("_")[1]
    pft = None
    for i, s in enumerate(site_info["site"]):
        if s == site:
            pft = site_info["pft"][i]
            pft = {"EBF": "DBF", "OSH": "SHB"}.get(pft, pft)
    if site == "AT-Mie":
        pft = "ENF_ATMie"
    if pft is None or pft.startswith("CRO"):
        continue
    if not os.path.exists(fp):
        continue
    df = pd.read_csv(fp, usecols=["TIMESTAMP_START", "TA_F", "GPP_NT_VUT_USTAR50", "NIGHT"])
    df["TIMESTAMP_START"] = pd.to_datetime(df["TIMESTAMP_START"].astype(str), format="%Y%m%d%H%M")
    df = df.replace(-9999.0, np.nan).dropna(subset=["TA_F"])
    nan_pct = df["GPP_NT_VUT_USTAR50"].isna().sum() / len(df) * 100
    df = df.dropna(subset=["GPP_NT_VUT_USTAR50"])
    if nan_pct > 20:
        print("skip", site, nan_pct); continue
    df.loc[df["NIGHT"] == 1, "GPP_NT_VUT_USTAR50"] = np.nan
    data[(pft, site)] = df
    print("loaded", pft, site, len(df), flush=True)

for clip, rnd in itertools.product([True, False], [0, 1]):
    res = []
    for (pft, site), df0 in data.items():
        df = df0.copy()
        if clip:
            df["GPP_NT_VUT_USTAR50"] = df["GPP_NT_VUT_USTAR50"].clip(lower=0)
        dd = df.set_index("TIMESTAMP_START").resample("D").agg({"TA_F": "mean", "GPP_NT_VUT_USTAR50": "mean"}).dropna()
        dd["YEAR"] = dd.index.year
        for y in dd["YEAR"].unique():
            t = fit_year(dd[dd["YEAR"] == y], rnd, pft + "_" + site, y)
            if t is not None:
                res.append((pft, site, int(y), t))
    r = pd.DataFrame(res, columns=["PFT", "site", "year", "Topt"])
    for withmie in (False, True):
        rr = r.copy()
        if withmie:
            rr.loc[rr.PFT == "ENF_ATMie", "PFT"] = "ENF"
        else:
            rr = rr[rr.PFT != "ENF_ATMie"]
        sm = rr.groupby(["PFT", "site"]).Topt.mean().groupby("PFT").mean()
        out = {p: round(float(sm.get(p, np.nan)), 2) for p in TARGET}
        print(f"clip={clip} round={rnd} ATMie={withmie} n={len(rr)}: {out}  target {TARGET}", flush=True)
        if clip and rnd == 0 and not withmie:
            rr.to_csv(os.path.join(os.path.dirname(__file__), "csv", "diag_round3_topt_current.csv"), index=False)
