# Reads the ranked percentile sets of v0.4, removed after v0.4 (vprm_params_topt_pXX.csv /
# param_percentiles.csv). Restore them first: WRF_VPRM_post/diag_round3_restore_ranked.sh
"""
diag_round3_sites_members.py -- round-3 check at the flux sites: how well do the
Topt-percentile parameter sets reproduce the observed GPP they are meant to represent?

For every site-year of the central V24 tuning (diff_evo_V24_SW_05, maxiter 42,
R2_NEE > 0) GPP is recomputed with VPRM_old on the tuning data (data preparation
executed verbatim from main_tune_VPRM.py, as in diag_round3_medianpair.py) for
  ALPS            class values (vprm_params_topt_p50.csv),
  pub_pXX         published sets (vprm_params_topt_pXX.csv: Topt, PAR0, lambda at pXX),
  rt_pXX          re-fitted class medians (vprm_params_topt_pXXrt.csv; MF central),
  Tonly_pXX       Topt at pXX, PAR0 and lambda of ALPS,
and reported as the bias of the GPP sum (sum model / sum obs - 1, time steps with
observed GPP) and the weighted NNSE of the tuning objective.
Writes diag_round3_sites_members.csv.   Usage: python diag_round3_sites_members.py
"""
import os, sys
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
VEG_ID = {"ENF": 1, "DBF": 2, "MF": 3, "GRA": 7}
PCTS = ["p10", "p25", "p75", "p90"]
POST = os.path.join(HERE, "..", "WRF_VPRM_post")


def table(name):
    t = pd.read_csv(os.path.join(POST, f"vprm_params_topt_{name}.csv"), comment="#").set_index("pft")
    return {pft: (float(t.loc[pft, "t_opt"]), float(t.loc[pft, "par0"]), float(t.loc[pft, "lambda"])) for pft in VEG_ID}


A = table("p50")
SETS = {"ALPS": A}
for p in PCTS:
    SETS[f"pub_{p}"] = table(p)
    SETS[f"rt_{p}"] = table(f"{p}rt")
    pub = SETS[f"pub_{p}"]
    SETS[f"Tonly_{p}"] = {pft: (pub[pft][0], A[pft][1], A[pft][2]) for pft in VEG_ID}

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
rows = []
for folder in folders:
    for f in glob(os.path.join(base_path, folder, f"*_optimized_params_old_diff_evo_{VERSION}_{ITER}.xlsx")):
        rows.append(pd.read_excel(f))
P = pd.concat(rows, ignore_index=True)
P = P[(P["R2_NEE"] > 0) & P.PFT.isin(list(VEG_ID))]

out = []
for folder in folders:
    site_name = folder.split("_")[1]
    Psy = P[P.site_ID == site_name]
    if Psy.empty:
        continue
    file_base = "_".join(folder.split("_")[0:4]); years = "_".join(folder.split("_")[4:6])
    file_path = base_path + folder + "/" + file_base + "_HH_" + years + ".csv"
    pft = Psy.PFT.iloc[0]
    ns = {"pd": pd, "np": np, "os": os, "glob": glob, "file_path": file_path, "single_year": False,
          "year_to_plot": 2012, "base_path": base_path, "folder": folder}
    exec(prep, ns)
    df = ns["df_site_and_modis"]; ts = ns["timestamp"]; gpp = ns["gpp"]; ru = ns["randunc"]
    Tmin, Tmax, LSWI_min, LSWI_max = ns["Tmin"], ns["Tmax"], ns["LSWI_min"], ns["LSWI_max"]
    for _, r in Psy.iterrows():
        year = int(r["Year"])
        dy = df[df[ts].dt.year == year].reset_index(drop=True)
        if len(dy) == 0:
            continue
        T2M, LSWI, EVI, PAR = dy[ns["t_air"]], dy["LSWI"], dy["250m_16_days_EVI"], dy["PAR"]
        mg = (~np.isnan(dy[gpp])).to_numpy()
        obs = dy[gpp][mg].to_numpy(float)
        res = {"site": site_name, "PFT": pft, "year": year, "obs_mean": float(obs.mean())}
        for k, S in SETS.items():
            topt, par0, lam = S[pft]
            G, _ = VPRM_old(topt, par0, 0.0, 0.0, lam, Tmin, Tmax, T2M, LSWI, LSWI_min, LSWI_max, EVI, PAR, VEG_ID[pft], 1)
            G = np.asarray(G, float)[mg]
            res[f"bias_{k}"] = float(G.sum() / obs.sum() - 1.0)
            res[f"nnse_{k}"] = NNSE(dy[gpp][mg].to_list(), G, dy[ru][mg])
        out.append(res)
    print("done", folder, pft, len(Psy), flush=True)
O = pd.DataFrame(out)
O.to_csv(os.path.join(HERE, "diag_round3_sites_members.csv"), index=False)
pd.set_option("display.width", 250)
keys = list(SETS)
for metric in ("bias", "nnse"):
    print(f"\nmedian {metric} over site-years, by class")
    print(O.groupby("PFT")[[f"{metric}_{k}" for k in keys]].median().T.round(3).to_string())
