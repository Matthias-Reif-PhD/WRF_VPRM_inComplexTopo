# Reads the ranked percentile sets of v0.4, removed after v0.4 (vprm_params_topt_pXX.csv /
# param_percentiles.csv). Restore them first: WRF_VPRM_post/diag_round3_restore_ranked.sh
"""
diag_round3_compensation.py -- round-3 check of the hypothesis that the Topt-percentile
parameter sets combine a low Topt with a low PAR0 (each parameter ranked separately),
whereas the fit raises PAR0 to compensate a lower Topt.

Reads the central V24 tuning (diff_evo_V24_SW_05, Topt fixed at the class value) and
the re-tuned runs with Topt fixed at each percentile (diff_evo_V24_SW_05_pXX) per
site-year, and reports per class (ENF, DBF, GRA):
  * medians of PAR0 and lambda at each Topt level (R2_NEE > 0 screening, as ALPS),
  * the share of site-years in which PAR0 (lambda) rises when Topt is lowered,
  * the median within-site-year Spearman correlation of Topt with PAR0 and lambda,
  * the change of the fit quality (NNSE_GPP, R2_GPP) relative to the central fit,
  * the published set values (param_percentiles.csv) for comparison.
Writes diag_round3_compensation_siteyears.csv and diag_round3_compensation_summary.csv.
Usage: python diag_round3_compensation.py
"""
import glob, os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from dotenv import load_dotenv

HERE = os.path.dirname(os.path.abspath(__file__))
load_dotenv(os.path.join(HERE, "..", ".env"))
FLX = os.path.join(os.getenv("SCRATCH_PATH"), "DATA/Fluxnet2015/Alps")
LEVELS = ["p10", "p25", "p50", "p75", "p90"]
TAG = {"p50": ""}  # central run has no percentile suffix
topt = pd.read_csv(os.path.join(HERE, "topt_percentiles.csv")).set_index("PFT")
pub = pd.read_csv(os.path.join(HERE, "param_percentiles.csv")).set_index(["PFT", "param"])

frames = []
for lev in LEVELS:
    suf = TAG.get(lev, f"_{lev}")
    fs = glob.glob(os.path.join(FLX, "FLX_*", f"*_optimized_params_old_diff_evo_V24_SW_05{suf}_42.xlsx"))
    d = pd.concat([pd.read_excel(f) for f in fs], ignore_index=True)
    d["level"] = lev
    frames.append(d[["site_ID", "PFT", "Year", "level", "Topt", "PAR0", "lambd", "R2_GPP", "NNSE_GPP", "R2_NEE"]])
A = pd.concat(frames, ignore_index=True)
A = A[A.PFT.isin(["ENF", "DBF", "GRA"])]
W = A.pivot_table(index=["PFT", "site_ID", "Year"], columns="level", values=["Topt", "PAR0", "lambd", "NNSE_GPP", "R2_GPP", "R2_NEE"])
W = W.dropna()  # site-years present at all five Topt levels
W.columns = [f"{v}_{l}" for v, l in W.columns]
W = W.reset_index()
# same screening as the ALPS class values: R2(NEE) > 0 in the central fit
W = W[W["R2_NEE_p50"] > 0].copy()
for lev in LEVELS:
    assert np.allclose(W[f"Topt_{lev}"], W.PFT.map(topt[lev])), lev

rho_p, rho_l = [], []
for _, r in W.iterrows():
    t = [r[f"Topt_{l}"] for l in LEVELS]
    rho_p.append(spearmanr(t, [r[f"PAR0_{l}"] for l in LEVELS])[0])
    rho_l.append(spearmanr(t, [r[f"lambd_{l}"] for l in LEVELS])[0])
W["rho_Topt_PAR0"] = rho_p
W["rho_Topt_lambda"] = rho_l
W.to_csv(os.path.join(HERE, "diag_round3_compensation_siteyears.csv"), index=False)

# class medians with the screening applied per run (as build_member_param_csvs_retuned.py)
M = A[A.R2_NEE > 0].groupby(["PFT", "level"])[["PAR0", "lambd"]].median()
rows = []
for pft, g in W.groupby("PFT"):
    for lev in LEVELS:
        row = dict(PFT=pft, level=lev, n_siteyears=len(g), n_sites=g.site_ID.nunique(),
                   Topt=topt.loc[pft, lev],
                   PAR0_refit_median=g[f"PAR0_{lev}"].median(),
                   lambda_refit_median=g[f"lambd_{lev}"].median(),
                   PAR0_refit_median_runscreen=M.loc[(pft, lev), "PAR0"],
                   lambda_refit_median_runscreen=M.loc[(pft, lev), "lambd"],
                   PAR0_published=pub.loc[(pft, "RAD0"), lev],
                   lambda_published=pub.loc[(pft, "lambd"), lev],
                   dNNSE_GPP_median=(g[f"NNSE_GPP_{lev}"] - g["NNSE_GPP_p50"]).median(),
                   dR2_GPP_median=(g[f"R2_GPP_{lev}"] - g["R2_GPP_p50"]).median())
        if lev != "p50":
            dp = g[f"PAR0_{lev}"] - g["PAR0_p50"]
            dl = g[f"lambd_{lev}"] - g["lambd_p50"]
            low = lev in ("p10", "p25")
            row["share_PAR0_opposite_to_Topt"] = float(((dp > 0) if low else (dp < 0)).mean())
            row["share_lambda_with_Topt"] = float(((dl < 0) if low else (dl > 0)).mean())
            row["PAR0_refit_ratio_median"] = float((g[f"PAR0_{lev}"] / g["PAR0_p50"]).median())
            row["lambda_refit_ratio_median"] = float((g[f"lambd_{lev}"] / g["lambd_p50"]).median())
        rows.append(row)
S = pd.DataFrame(rows)
S.to_csv(os.path.join(HERE, "diag_round3_compensation_summary.csv"), index=False)
pd.set_option("display.width", 250)
print(S.round(4).to_string(index=False))
print("\nwithin-site-year Spearman correlation of Topt with PAR0 / lambda (median, share < 0)")
for pft, g in W.groupby("PFT"):
    print(f"{pft}: n={len(g)}  rho(Topt,PAR0) median {g.rho_Topt_PAR0.median():+.2f}, "
          f"share<0 {np.mean(g.rho_Topt_PAR0 < 0):.2f} | rho(Topt,lambda) median "
          f"{g.rho_Topt_lambda.median():+.2f}, share>0 {np.mean(g.rho_Topt_lambda > 0):.2f}")
g = W
print(f"all: n={len(g)}  rho(Topt,PAR0) median {g.rho_Topt_PAR0.median():+.2f}, share<0 "
      f"{np.mean(g.rho_Topt_PAR0 < 0):.2f} | rho(Topt,lambda) median {g.rho_Topt_lambda.median():+.2f}, "
      f"share>0 {np.mean(g.rho_Topt_lambda > 0):.2f}")
