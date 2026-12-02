"""
build_param_csv_V25_swaps.py (round 3, Table 2 analysis)
One-at-a-time swaps from the published ALPS table (vprm_params_topt_p50.csv, V24) to
ALPS V25 (vprm_params_V25.csv), for an exact decomposition of the V25 - V24 domain
difference: the domain flux is the class-fraction-weighted sum of per-class fluxes, and
GPP (R_eco) of a class depends only on its own t_opt, par0, lambda (alpha, beta), so the
class swaps add up to the total.
  V25swap_<PFT>  (ENF, DBF, MF, GRA, CRO): that class's full row from V25
  V25swap_topt   only t_opt of ENF/DBF/MF/GRA from V25 (separates T_opt from PAR0/lambda)
Output (new files): vprm_params_V25swap_<X>.csv
"""
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
v24 = pd.read_csv(os.path.join(HERE, "vprm_params_topt_p50.csv"), comment="#")
v25 = pd.read_csv(os.path.join(HERE, "vprm_params_V25.csv"), comment="#")
assert list(v24.pft) == list(v25.pft)
cols = ["t_opt", "par0", "lambda", "alpha", "beta"]
for name in ["ENF", "DBF", "MF", "GRA", "CRO", "topt"]:
    out = v24.copy()
    if name == "topt":
        m = out.pft.isin(["ENF", "DBF", "MF", "GRA"])
        out.loc[m, "t_opt"] = v25.loc[m, "t_opt"]
    else:
        m = out.pft == name
        out.loc[m, cols] = v25.loc[m, cols].values
    p = os.path.join(HERE, f"vprm_params_V25swap_{name}.csv")
    if os.path.exists(p):
        raise SystemExit(f"{p} exists -- not overwriting")
    out.to_csv(p, index=False)
    print(name, "->", os.path.basename(p))
    print(out[out.pft.isin(["ENF", "DBF", "MF", "GRA", "CRO"])][["pft"] + cols].to_string(index=False))
