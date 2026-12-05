"""
build_member_param_csvs_V25.py (round 3)
======================================================================
The five-member T_opt percentile ensemble of a V25 calibration (VPRM_CALIB, default
V25_DT = the paper calibration), in the format of
build_member_param_csvs.py (V24), for recompute_vprm_fluxes.py and the WRF-P
online channels 9-13 (wrfp_blocks_V25.py).

central = vprm_params_<CALIB>.csv (build_param_csv_V25.py; T_opt = mean of site means).

p10, p25, p75, p90 -- for ENF, DBF, MF and GRA:
  - T_opt fixed at that percentile of the per-site mean T_opt of the class
    (VPRM_tools/topt_percentiles.csv; built on the same per-site means as the
    V25 central value);
  - PAR0 and lambda re-fitted per site-year with that T_opt by the same method
    (V25_DT: DT partitioning, inverse_norm weight, seed 42; tags diff_evo_V25_DT_pXX)
    and aggregated as the central table: mean of the per-site means after R2(NEE) > 0;
  - alpha, beta (identical to the central fit: same data, same seed, the R_eco
    objective does not depend on T_opt -- checked below), t_min/t_max and the
    SHB/SAV/CRO rows stay at the central values.

Outputs (new files, never overwritten):
  WRF_VPRM_post/vprm_params_<CALIB>_p{10,25,75,90}.csv   (tags <CALIB>_pXX)
  VPRM_tools/param_percentiles_<CALIB>.csv  (PFT x {RAD0, lambd} x p10..p90, p50 = central)
======================================================================
"""
import glob, os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "VPRM_tools")
FLX = os.path.join(os.getenv("SCRATCH_PATH", "/scratch/c7071034"), "DATA/Fluxnet2015/Alps")
CALIB = os.getenv("VPRM_CALIB", "V25_DT")  # V25 (NT) or V25_DT
CEN_CSV = os.path.join(HERE, f"vprm_params_{CALIB}.csv")
VARY = ["ENF", "DBF", "MF", "GRA"]
REFIT = ["p10", "p25", "p75", "p90"]
P = ["PAR0", "lambd", "alpha", "beta"]

outs = [os.path.join(HERE, f"vprm_params_{CALIB}_{p}.csv") for p in REFIT]
outs.append(os.path.join(TOOLS, f"param_percentiles_{CALIB}.csv"))
for p in outs:
    if os.path.exists(p):
        raise SystemExit(f"{p} exists -- not overwriting")


def fits(tag):
    fs = sorted(glob.glob(os.path.join(FLX, "FLX_*", f"*_optimized_params_old_{tag}_42.xlsx")))
    if len(fs) != 19:
        raise SystemExit(f"{tag}: expected 19 site files, found {len(fs)}")
    d = pd.concat([pd.read_excel(f) for f in fs], ignore_index=True)
    return d[d.R2_NEE > 0]


topt = pd.read_csv(os.path.join(TOOLS, "topt_percentiles.csv")).set_index("PFT")
cen = pd.read_csv(CEN_CSV, comment="#")
c_fit = fits(f"diff_evo_{CALIB}").set_index(["site_ID", "Year"]).sort_index()
members = {"p50": cen.set_index("pft")}
for pct in REFIT:
    d = fits(f"diff_evo_{CALIB}_{pct}")
    m = d.set_index(["site_ID", "Year"]).sort_index()
    same = m.index.equals(c_fit.index)
    dab = (m[["alpha", "beta"]] - c_fit[["alpha", "beta"]]).abs().max().max() if same else float("nan")
    print(f"{pct}: {len(d)} site-years, same site-years as central: {same}, "
          f"max |d alpha, beta| vs central {dab:.2e}")
    sm = d.groupby(["PFT", "site_ID"])[["Topt", "PAR0", "lambd"]].mean().groupby("PFT").mean()
    out = cen.copy()
    for pft in VARY:
        assert abs(sm.loc[pft, "Topt"] - topt.loc[pft, pct]) < 1e-6, (pct, pft)
        i = out.index[out.pft == pft][0]
        out.loc[i, "t_opt"] = float(topt.loc[pft, pct])
        out.loc[i, "par0"] = round(float(sm.loc[pft, "PAR0"]), 4)
        out.loc[i, "lambda"] = round(float(sm.loc[pft, "lambd"]), 4)
    p = os.path.join(HERE, f"vprm_params_{CALIB}_{pct}.csv")
    out.to_csv(p, index=False)
    print(out[["pft", "t_opt", "par0", "lambda", "alpha", "beta"]].to_string(index=False))
    members[pct] = out.set_index("pft")

rows = []
for pft in VARY:
    for name, col in (("RAD0", "par0"), ("lambd", "lambda")):
        r = {"PFT": pft, "param": name}
        for pct in ["p10", "p25", "p50", "p75", "p90"]:
            r[pct] = float(members[pct].loc[pft, col])
        rows.append(r)
p = os.path.join(TOOLS, f"param_percentiles_{CALIB}.csv")
pd.DataFrame(rows).to_csv(p, index=False)
print("wrote", p)
