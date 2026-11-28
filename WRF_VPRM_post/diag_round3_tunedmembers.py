# Reads the ranked percentile sets of v0.4, removed after v0.4 (vprm_params_topt_pXX.csv /
# param_percentiles.csv). Restore them first: WRF_VPRM_post/diag_round3_restore_ranked.sh
"""
diag_round3_tunedmembers.py -- round-3 check: the alternative calibrations used in the
paper (vprm_params_topt_pXX.csv, built by build_member_param_csvs.py) take PAR0/lambda
as the same percentile of the per-site means of the CENTRAL fit, whereas the text says
PAR0/lambda are tuned against each Topt percentile. The tuned runs exist
(diff_evo_V24_SW_05_pXX, class medians below). This script compares the 24-day 1 km
domain-mean GPP of both member definitions with the central run (area of analysis,
12 clear + 12 cloudy days). R_eco is identical in all members, so dNEE = -dGPP.
"""
import glob, os, sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path
import numpy as np, pandas as pd, netCDF4 as nc
from dotenv import load_dotenv
ROOT = Path(__file__).resolve().parents[1]
load_dotenv(ROOT / ".env")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from recompute_vprm_fluxes import compute_fluxes, load_params, _load_vprm_input  # noqa
SCRATCH = os.getenv("SCRATCH_PATH"); HERE = Path(__file__).resolve().parent
FLX = f"{SCRATCH}/DATA/Fluxnet2015/Alps/"

def tuned_table(tag):
    fs = glob.glob(FLX + f"FLX_*/*_optimized_params_old_diff_evo_V24_SW_05_{tag}_42.xlsx")
    d = pd.concat([pd.read_excel(f) for f in fs], ignore_index=True)
    d = d[d.R2_NEE > 0]
    med = d.groupby("PFT")[["Topt", "PAR0", "lambd"]].median()
    t = pd.read_csv(HERE / f"vprm_params_topt_{tag}.csv", comment="#")
    for pft in ("ENF", "DBF", "GRA"):
        i = t.index[t.pft == pft][0]
        t.loc[i, ["t_opt", "par0", "lambda"]] = med.loc[pft, ["Topt", "PAR0", "lambd"]].values
    out = HERE / f"diag_vprm_params_topt_{tag}_tuned.csv"
    t.to_csv(out, index=False)
    return out, t

sets = {"p50": HERE / "vprm_params_topt_p50.csv"}
for tag in ("p10", "p25", "p75", "p90"):
    sets[tag + "_used"] = HERE / f"vprm_params_topt_{tag}.csv"
    p, t = tuned_table(tag)
    sets[tag + "_tuned"] = p
    print(tag, "tuned table:\n", t.to_string(index=False), flush=True)
P = {k: load_params(v) for k, v in sets.items()}

res = {}
for sim in ("", "_cloudy"):
    path = f"{SCRATCH}/DATA/WRFOUT/WRFOUT_ALPS_1km{sim}"
    files = sorted(os.path.basename(f) for f in glob.glob(path + "/wrfout_d02*"))
    byday = defaultdict(list)
    for f in files:
        t = datetime.strptime(f.split("_")[2] + "_" + f.split("_")[3], "%Y-%m-%d_%H:%M:%S")
        if datetime(2012, 1, 1) <= t <= datetime(2012, 12, 31, 23):
            byday[t.date()].append((t, f))
    flist = [f for d in sorted(byday) if len(byday[d]) == 24 for _, f in sorted(byday[d])]
    acc = {k: [] for k in P}; vc = {}
    for f in flist:
        g = nc.Dataset(os.path.join(path, f)); sl = (0, slice(10, -10), slice(10, -10))
        T = np.asarray(g["T2"][sl], float) - 273.15; S = np.asarray(g["SWDOWN"][sl], float)
        aoa = (np.asarray(g["LANDMASK"][sl]) == 1) & (np.asarray(g["VAR"][sl]) >= 200); g.close()
        day = f.split("_")[2]
        if day not in vc:
            vc[day] = _load_vprm_input(f"{SCRATCH}/DATA/VPRM_input/vprm_corine_1km/vprm_input_d02_{day}_00:00:00.nc", True)
        for k in P:
            G, R, _ = compute_fluxes(S, T, vc[day], P[k])
            acc[k].append((float(np.mean(G[aoa])), float(np.mean(R[aoa]))))
    res[sim] = {k: np.array(v).mean(axis=0) for k, v in acc.items()}
    print("done", sim or "_clear", len(flist), flush=True)
rows = []
for k in P:
    g = 0.5 * (res[""][k][0] + res["_cloudy"][k][0]); r = 0.5 * (res[""][k][1] + res["_cloudy"][k][1])
    rows.append((k, g, r, r - g))
D = pd.DataFrame(rows, columns=["set", "GPP", "RECO", "NEE"]).set_index("set")
c = D.loc["p50"]
D["dGPP"] = D.GPP - c.GPP; D["dGPP_%"] = 100 * D.dGPP / c.GPP
D["dNEE"] = D.NEE - c.NEE; D["dNEE_%"] = 100 * D.dNEE / abs(c.NEE)
print(D.round(3).to_string())
D.to_csv(HERE / "csv" / "diag_round3_tunedmembers.csv")
