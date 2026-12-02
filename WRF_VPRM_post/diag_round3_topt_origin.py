"""
diag_round3_topt_origin.py -- round-3 check (Part A of
PROMPT_cluster_Topt_origin_weighting_check.md): which variant of the per-site-year
T_opt fit and of the class aggregation reproduces the central T_opt hard-coded in
VPRM_tools/main_tune_VPRM.py on 2026-06-28 (a726214):
    ENF 16.42, DBF 23.94, MF 19.60, GRA 18.56 (and WET 20.23, no WET data here)?

Extends diag_round3_topt_variants.py. The fit is copied from
Fig3b_AppxG10_G11_Topt_tuneParam.py (identical to the fit block of
FigAppxE1ac_E17_E18_Topt_tuneParam.py at e89e124, 2026-06-28):
Gaussian with p0, RMSE threshold 2 -> bounded cubic maximum, colours
green (in range) / yellow (extrapolated) / red (fallback to default_Topt),
5-30 degC plausibility, CRO excluded, sites with > 20 % missing GPP skipped.

Fit variants (re-fitted, one switch at a time from BASE):
    BASE      GPP_NT_VUT_USTAR50, clip GPP >= 0, 1-degC bins, daily means, TA_F >= 3
    DT        GPP_DT_VUT_USTAR50 instead of NT
    noclip    no clipping of negative GPP
    round1    0.1-degC bins
    noTA3     no TA_F >= 3 threshold
    HH        half-hourly daytime values instead of daily means
    nonanskip no 20 % missing-data site skip
    NEE_r1    round-1 fit: mirrored Gaussian on NEE_VUT_REF (no p0, no clip), cubic minimum
Post-hoc switches (applied to every fit variant):
    red       drop (as in topt_raw_persiteyear.csv) | default (keep the fallback value,
              i.e. all site-years) | raw (keep the fitted value where only the
              plausibility range rejected it)
    yellow    keep | drop (extrapolated optima)
    range     5-30 | none | 0-40 | 3-35 | 10-30
    agg       mean of site means | median of site means | pooled mean |
              pooled median | mean of site medians

Writes (new files only):
    csv/diag_round3_topt_origin_persiteyear.csv   one row per fit variant x site-year
    csv/diag_round3_topt_origin_summary.csv       one row per variant combination
"""
import os, itertools, warnings
import numpy as np, pandas as pd
from scipy.optimize import curve_fit, minimize
from dotenv import load_dotenv
from pathlib import Path

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
load_dotenv(HERE.parent / ".env")
base_path = os.path.join(os.getenv("SCRATCH_PATH"), "DATA/Fluxnet2015/Alps/")
site_info = pd.read_csv(os.path.join(base_path, "site_info_all_FLUXNET2015.csv"))
OUT_PSY = HERE / "csv" / "diag_round3_topt_origin_persiteyear.csv"
OUT_SUM = HERE / "csv" / "diag_round3_topt_origin_summary.csv"
if OUT_SUM.exists():
    raise SystemExit(f"{OUT_SUM} exists -- not overwriting")
REUSE_FITS = OUT_PSY.exists()  # fits already done: only redo the aggregation

TARGET = {"ENF": 16.42, "DBF": 23.94, "MF": 19.60, "GRA": 18.56}
# default_Topt of Fig3b; its MF key is "MF_", so MF falls back to None there
DEFAULT = {"ENF": 20.0, "DBF": 20.0, "MF": np.nan, "GRA": 18.0}
COLS = ["TIMESTAMP_START", "TA_F", "GPP_NT_VUT_USTAR50", "GPP_DT_VUT_USTAR50",
        "NEE_VUT_REF", "NIGHT"]


def gaussian(x, a, b, c):
    return a * np.exp(-((x - b) ** 2) / (2 * c**2))


def mirrored_gaussian(x, a, b, c):
    return -a * np.exp(-((x - b) ** 2) / (2 * c**2))


def cubic(x, a, b, c, d):
    return a * x**3 + b * x**2 + c * x + d


def cubic_ext(co, xr, sign):
    """sign=+1: maximum (GPP), sign=-1: minimum (NEE), bounded to the bins."""
    xr = np.asarray(xr)
    r = minimize(lambda x: -sign * cubic(x, *co), np.mean(xr), bounds=[(xr.min(), xr.max())])
    return float(r.x[0])


def fit_bins(mv, col, tmax, nee):
    """Return (Topt_fit, colour, method) exactly as in Fig3b (or the round-1 NEE fit)."""
    x, y = mv.index.values.astype(float), mv[col].values
    try:
        if nee:
            popt, _ = curve_fit(mirrored_gaussian, x, y, maxfev=10000)
            fc = mirrored_gaussian(x, *popt)
        else:
            popt, _ = curve_fit(gaussian, x, y, p0=[y.max(), x[np.argmax(y)], 8.0], maxfev=10000)
            fc = gaussian(x, *popt)
        topt = float(popt[1])
        if np.sqrt(np.mean((y - fc) ** 2)) > 2.0:  # "ENF_DE-Lbk" 2012 override never matches (site is DE-Lkb)
            raise RuntimeError
        if topt < tmax:
            return topt, "green", "gauss"
        if topt > tmax:
            return topt, "yellow", "gauss"
        return topt, "red", "gauss_eq_max"
    except RuntimeError:
        try:
            pp, _ = curve_fit(cubic, x, y, maxfev=10000)
            topt = cubic_ext(pp, x, -1 if nee else +1)
            return topt, ("yellow" if topt > tmax else "green"), "cubic"
        except RuntimeError:
            return np.nan, "red", "fail"
    except Exception as e:  # would crash Fig3b; record instead
        return np.nan, "red", f"error:{type(e).__name__}"


FIT_VARIANTS = {
    "BASE": {},
    "DT": {"col": "GPP_DT_VUT_USTAR50"},
    "noclip": {"clip": False},
    "round1": {"rnd": 1},
    "noTA3": {"ta3": False},
    "HH": {"daily": False},
    "nonanskip": {"nanskip": False},
    "NEE_r1": {"col": "NEE_VUT_REF", "clip": False, "nee": True},
}
BASE_OPT = {"col": "GPP_NT_VUT_USTAR50", "clip": True, "rnd": 0, "ta3": True,
            "daily": True, "nanskip": True, "nee": False}

# ---- load each site once ----
raw = {}
for folder in ([] if REUSE_FITS else sorted(os.listdir(base_path))):
    if not folder.startswith("FLX_"):
        continue
    site = folder.split("_")[1]
    m = site_info[site_info.site == site]
    if m.empty:
        continue
    pft = {"EBF": "DBF", "OSH": "SHB"}.get(m.pft.iloc[0], m.pft.iloc[0])
    if pft not in TARGET:  # CRO is excluded in Fig3b; no other class here
        continue
    fb = "_".join(folder.split("_")[0:4]); yrs = "_".join(folder.split("_")[4:6])
    fp = os.path.join(base_path, folder, f"{fb}_HH_{yrs}.csv")
    hdr = pd.read_csv(fp, nrows=0).columns
    df = pd.read_csv(fp, usecols=[c for c in COLS if c in hdr])
    df["TIMESTAMP_START"] = pd.to_datetime(df["TIMESTAMP_START"].astype(str), format="%Y%m%d%H%M")
    raw[(pft, site)] = df.replace(-9999.0, np.nan)
    print("loaded", pft, site, len(df), flush=True)

# ---- fit ----
rows = []
for vname, vopt in ({} if REUSE_FITS else FIT_VARIANTS).items():
    o = {**BASE_OPT, **vopt}
    col = o["col"]
    for (pft, site), df0 in raw.items():
        if col not in df0:
            continue
        df = df0.dropna(subset=["TA_F"]).copy()
        nan_pct = df[col].isna().sum() / len(df) * 100
        df = df.dropna(subset=[col])
        if o["nanskip"] and nan_pct > 20:
            print(f"[{vname}] skip {site}: {nan_pct:.1f} % missing", flush=True)
            continue
        df.loc[df["NIGHT"] == 1, col] = np.nan
        if o["clip"]:
            df[col] = df[col].clip(lower=0)
        df = df.set_index("TIMESTAMP_START")[["TA_F", col]]
        dd = df.resample("D").mean().dropna() if o["daily"] else df.dropna()
        for y in sorted(dd.index.year.unique()):
            dy = dd[dd.index.year == y].copy()
            if o["ta3"]:
                dy = dy[dy["TA_F"] >= 3]
            if len(dy) < 4:
                continue
            dy["r"] = dy["TA_F"].round(o["rnd"])
            mv = dy.groupby("r").mean()
            topt, colr, meth = fit_bins(mv, col, dy["r"].max(), o["nee"])
            rows.append([vname, pft, site, int(y), topt, colr, meth, float(dy["TA_F"].mean())])
    print(f"fit variant {vname}: {sum(r[0] == vname for r in rows)} site-years", flush=True)

if REUSE_FITS:
    psy = pd.read_csv(OUT_PSY)
    print("reusing fits from", OUT_PSY)
else:
    psy = pd.DataFrame(rows, columns=["fit", "PFT", "site", "year", "Topt_fit", "colour", "method", "T_mean"])
    psy.to_csv(OUT_PSY, index=False)

# ---- post-hoc switches and aggregation ----
RANGES = {"5-30": (5, 30), "none": (-np.inf, np.inf), "0-40": (0, 40), "3-35": (3, 35), "10-30": (10, 30)}
AGG = {
    "mean_sitemean": lambda d: d.groupby("site").Tv.mean().mean(),
    "median_sitemean": lambda d: d.groupby("site").Tv.mean().median(),
    "pooled_mean": lambda d: d.Tv.mean(),
    "pooled_median": lambda d: d.Tv.median(),
    "mean_sitemedian": lambda d: d.groupby("site").Tv.median().mean(),
}
summ = []
for (fit, rng, red, yel) in itertools.product(FIT_VARIANTS, RANGES, ["drop", "default", "raw"], ["keep", "drop"]):
    d = psy[psy.fit == fit].copy()
    lo, hi = RANGES[rng]
    out_rng = (d.Topt_fit < lo) | (d.Topt_fit > hi)
    is_red = (d.colour == "red") | out_rng | d.Topt_fit.isna()
    d["Tv"] = d.Topt_fit
    if red == "drop":
        d = d[~is_red]
    elif red == "default":
        d.loc[is_red, "Tv"] = d.loc[is_red, "PFT"].map(DEFAULT)
    else:  # raw: keep fitted value if only the range rejected it; real fit failures -> default
        fail = (d.colour == "red") | d.Topt_fit.isna()
        d.loc[fail, "Tv"] = d.loc[fail, "PFT"].map(DEFAULT)
    if yel == "drop":
        d = d[d.colour != "yellow"]
    d = d.dropna(subset=["Tv"])
    for an, af in AGG.items():
        vals = {p: float(af(d[d.PFT == p])) if (d.PFT == p).any() else np.nan for p in TARGET}
        dev = {p: vals[p] - TARGET[p] for p in TARGET}
        summ.append({"fit": fit, "range": rng, "red": red, "yellow": yel, "agg": an,
                     "n_siteyears": len(d), **{p: round(vals[p], 3) for p in TARGET},
                     **{f"d{p}": round(dev[p], 3) for p in TARGET},
                     "max_abs_dev": round(max(abs(v) for v in dev.values()), 3)})
S = pd.DataFrame(summ).sort_values("max_abs_dev")
S.to_csv(OUT_SUM, index=False)
pd.set_option("display.width", 250)
print("\nTARGET", TARGET)
print("\n== BASE reproduction (should equal topt_raw_persiteyear.csv: 16.20/23.80/19.60/18.75, n=136)")
print(S[(S.fit == "BASE") & (S.range == "5-30") & (S.red == "drop") & (S.yellow == "keep")].to_string(index=False))
print("\n== one switch at a time (mean of site means, 5-30, red drop, yellow keep)")
print(S[(S.range == "5-30") & (S.red == "drop") & (S.yellow == "keep") & (S["agg"] == "mean_sitemean")].to_string(index=False))
print("\n== 25 closest combinations")
print(S.head(25).to_string(index=False))
print("\nexact matches (all four within 0.005):", int((S.max_abs_dev <= 0.005).sum()))
