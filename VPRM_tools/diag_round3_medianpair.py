"""
diag_round3_medianpair.py -- round-3 check (R-8c): how well do the class values
of ALPS (separate pooled medians of PAR0/lambda and alpha/beta over all site-years,
Table C3) fit the individual site-years, compared with each site-year's own
optimum and with an aggregation like that of T_opt (mean of the per-site means)?

For every site-year of the V24 tuning (diff_evo_V24_SW_05, maxiter 42) the weighted
NNSE of the objective function (calculate_NNSE_randunc, as minimized in
main_tune_VPRM.py) is recomputed for GPP (T_opt fixed at the class value) and R_eco
with three parameter sets: the stored site-year optimum ("opt"), the ALPS class
medians ("med") and the mean of the per-site means ("sitemean"). The data
preparation is executed verbatim from main_tune_VPRM.py (lines between the markers
"Read FLUXNET Data" and "first guess of parameters").
Usage: python diag_round3_medianpair.py   (all FLX_* folders; writes csv)
"""
import os, re, sys
from glob import glob
import numpy as np
import pandas as pd
from dotenv import load_dotenv
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
load_dotenv(os.path.join(HERE, "..", ".env"))
from VPRM import VPRM_old  # noqa: E402
SCRATCH_PATH = os.getenv("SCRATCH_PATH")
base_path = f"{SCRATCH_PATH}/DATA/Fluxnet2015/Alps/"
VERSION, ITER = "V24_SW_05", 42
T_OPT = {"ENF": 16.42, "DBF": 23.94, "MF": 19.60, "SHB": 20.0, "WET": 20.23, "CRO": 22.0, "GRA": 18.56}
VEG_ID = {"ENF": 1, "DBF": 2, "MF": 3, "SHB": 4, "WET": 5, "CRO": 6, "GRA": 7}

src = open(os.path.join(HERE, "main_tune_VPRM.py")).read().split("\n")
i0 = next(i for i, l in enumerate(src) if "Read FLUXNET Data" in l)
i1 = next(i for i, l in enumerate(src) if "first guess  of parameters" in l)
prep = "\n".join(l[4:] if l.startswith("    ") else l for l in src[i0:i1])
nnse_src = "\n".join(src[next(i for i, l in enumerate(src) if l.startswith("def calculate_NNSE_randunc")):
                         next(i for i, l in enumerate(src) if l.startswith("def main"))])
ns_fun = {"np": np}
exec(nnse_src, ns_fun)
NNSE = ns_fun["calculate_NNSE_randunc"]

site_info = pd.read_csv(base_path + "site_info_all_FLUXNET2015.csv")
folders = sorted(f for f in os.listdir(base_path) if f.startswith("FLX_") and os.path.isdir(base_path + f))

# stored site-year parameters
rows = []
for folder in folders:
    for f in glob(os.path.join(base_path, folder, f"*_optimized_params_old_diff_evo_{VERSION}_{ITER}.xlsx")):
        rows.append(pd.read_excel(f))
P = pd.concat(rows, ignore_index=True)
P = P[P["R2_NEE"] > 0]  # same screening as Fig3b before the class medians
med = P.groupby("PFT")[["PAR0", "lambd", "alpha", "beta"]].median()
sm = P.groupby(["PFT", "site_ID"])[["PAR0", "lambd", "alpha", "beta"]].mean().groupby("PFT").mean()
print("pooled medians\n", med, "\nmean of per-site means\n", sm, flush=True)

out = []
for folder in folders:
    site_name = folder.split("_")[1]
    file_base = "_".join(folder.split("_")[0:4]); years = "_".join(folder.split("_")[4:6])
    file_path = base_path + folder + "/" + file_base + "_HH_" + years + ".csv"
    target_pft = None
    for i, s in enumerate(site_info["site"]):
        if s == site_name:
            target_pft = {"EBF": "DBF", "OSH": "SHB"}.get(site_info["pft"][i], site_info["pft"][i])
    if target_pft not in T_OPT or target_pft not in med.index:
        print("skip", folder, target_pft); continue
    ns = {"pd": pd, "np": np, "os": os, "glob": glob, "file_path": file_path, "single_year": False,
          "year_to_plot": 2012, "base_path": base_path, "folder": folder}
    exec(prep, ns)
    df = ns["df_site_and_modis"]; ts = ns["timestamp"]; gpp = ns["gpp"]; reco = ns["r_eco"]; ru = ns["randunc"]
    Tmin, Tmax, LSWI_min, LSWI_max = ns["Tmin"], ns["Tmax"], ns["LSWI_min"], ns["LSWI_max"]
    Psy = P[P.site_ID == site_name]
    for _, r in Psy.iterrows():
        year = int(r["Year"])
        dy = df[df[ts].dt.year == year].reset_index(drop=True)
        if len(dy) == 0:
            continue
        T2M, LSWI, EVI, PAR = dy[ns["t_air"]], dy["LSWI"], dy["250m_16_days_EVI"], dy["PAR"]
        topt = float(r["Topt"])
        res = {"site": site_name, "PFT": target_pft, "year": year, "Topt": topt}
        sets = {"opt": (r["PAR0"], r["lambd"], r["alpha"], r["beta"]),
                "med": tuple(med.loc[target_pft, ["PAR0", "lambd", "alpha", "beta"]]),
                "sitemean": tuple(sm.loc[target_pft, ["PAR0", "lambd", "alpha", "beta"]])}
        mg = ~np.isnan(dy[gpp]); mr = ~np.isnan(dy[reco])
        for k, (par0, lam, al, be) in sets.items():
            G, R = VPRM_old(topt, par0, al, be, lam, Tmin, Tmax, T2M, LSWI, LSWI_min, LSWI_max, EVI, PAR, VEG_ID[target_pft], 1)
            res[f"nnse_gpp_{k}"] = NNSE(dy[gpp][mg].to_list(), np.array(G)[mg], dy[ru][mg])
            res[f"nnse_reco_{k}"] = NNSE(dy[reco][mr].to_list(), np.array(R)[mr], dy[ru][mr])
        out.append(res)
    print("done", folder, len(Psy), flush=True)
O = pd.DataFrame(out)
O.to_csv(os.path.join(HERE, "diag_round3_medianpair.csv"), index=False)
print(O.groupby("PFT")[[c for c in O.columns if c.startswith("nnse")]].median().round(3))
print(O[[c for c in O.columns if c.startswith("nnse")]].median().round(3))
