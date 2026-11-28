"""
build_member_param_csvs.py
======================================================================
Build the five percentile parameter sets (the "percentile ensemble")
consumed by recompute_vprm_fluxes.py, the figure scripts and the WRF-P
online channels 9-13 (written by wrfp_percentile_blocks.py).

p50 = ALPS: a copy of vprm_params_newGPP_V24.csv (the central calibration).

p10, p25, p75, p90 -- for ENF, DBF, MF and GRA:
  - Topt fixed at that percentile of the per-site mean Topt of the class
    (VPRM_tools/topt_percentiles.csv);
  - PAR0 and lambda re-fitted per site-year with that Topt
    (VPRM_tools/submit_jobs_topt_sensitivity.sh / _MF.sh ->
    $SCRATCH/DATA/Fluxnet2015/Alps/FLX_*/
    *_optimized_params_old_diff_evo_V24_SW_05_pXX_42.xlsx), and taken as
    the class median after the same R2(NEE) > 0 screening as ALPS;
  - alpha and beta, Tmin/Tmax and the SHB/SAV/CRO rows stay at ALPS.

Outputs:
  WRF_VPRM_post/vprm_params_topt_p50.csv
  WRF_VPRM_post/vprm_params_topt_p{10,25,75,90}rt.csv   (tags topt_pXXrt)
  VPRM_tools/param_percentiles_rt.csv  (PFT x {RAD0, lambd} x p10..p90; read
                                        by Fig11_linPertComp_hourly_mean.py)

Note: up to release v0.4 the sets p10..p90 took PAR0 and lambda at the same
percentile of the per-site means of the central fit, ranked separately
(derive_param_members.py -> param_percentiles.csv -> vprm_params_topt_pXX.csv).
Those files were removed; see git history at 3cfb19e.
======================================================================
"""
import argparse
import glob
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "VPRM_tools")
FLX = os.path.join(os.getenv("SCRATCH_PATH", "/scratch/c7071034"), "DATA/Fluxnet2015/Alps")
V24_CSV = os.path.join(HERE, "vprm_params_newGPP_V24.csv")
VARY = ["ENF", "DBF", "MF", "GRA"]
REFIT = ["p10", "p25", "p75", "p90"]


def main(outdir_post, outdir_tools):
    topt = pd.read_csv(os.path.join(TOOLS, "topt_percentiles.csv")).set_index("PFT")
    cen = pd.read_csv(V24_CSV, comment="#")
    p = os.path.join(outdir_post, "vprm_params_topt_p50.csv")
    cen.to_csv(p, index=False)
    print("p50 (ALPS) ->", os.path.basename(p))

    members = {"p50": cen.set_index("pft")}
    for pct in REFIT:
        fs = sorted(glob.glob(os.path.join(
            FLX, "FLX_*", f"*_optimized_params_old_diff_evo_V24_SW_05_{pct}_42.xlsx")))
        d = pd.concat([pd.read_excel(f) for f in fs], ignore_index=True)
        d = d[d.R2_NEE > 0]
        med = d.groupby("PFT")[["Topt", "PAR0", "lambd"]].median()
        out = cen.copy()
        for pft in VARY:
            # the re-fit ran with Topt fixed at the percentile -- check it
            assert abs(med.loc[pft, "Topt"] - topt.loc[pft, pct]) < 1e-6, (pct, pft)
            i = out.index[out.pft == pft][0]
            out.loc[i, "t_opt"] = float(topt.loc[pft, pct])
            out.loc[i, "par0"] = round(float(med.loc[pft, "PAR0"]), 4)
            out.loc[i, "lambda"] = round(float(med.loc[pft, "lambd"]), 4)
        p = os.path.join(outdir_post, f"vprm_params_topt_{pct}rt.csv")
        out.to_csv(p, index=False)
        print(pct, len(fs), "files,", len(d), "site-years ->", os.path.basename(p))
        print(out[["pft", "t_opt", "par0", "lambda", "alpha", "beta"]].to_string(index=False))
        members[pct] = out.set_index("pft")

    rows = []
    for pft in VARY:
        for name, col in (("RAD0", "par0"), ("lambd", "lambda")):
            r = {"PFT": pft, "param": name}
            for pct in ["p10", "p25", "p50", "p75", "p90"]:
                r[pct] = float(members[pct].loc[pft, col])
            rows.append(r)
    p = os.path.join(outdir_tools, "param_percentiles_rt.csv")
    pd.DataFrame(rows).to_csv(p, index=False)
    print("wrote", p)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", help="write all outputs here instead of the repo (for checks)")
    a = ap.parse_args()
    main(a.outdir or HERE, a.outdir or TOOLS)
