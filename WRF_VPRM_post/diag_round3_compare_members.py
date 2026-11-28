# Compares the ranked sets of v0.4 (tags topt_pXX, extracted csv/ files kept in the repo)
# with the re-fitted sets (topt_pXXrt) used from round 3 on.
"""
diag_round3_compare_members.py (round 3): effects of the four Topt-percentile
calibrations, published members (topt_pXX, PAR0/lambda = percentiles of the per-site
means of the central fit) vs. re-tuned members (topt_pXXrt, PAR0/lambda re-fitted at
each Topt percentile; MF central). Same loader and season means as Fig. 7/Table E2
(load_regime, _smean; clear + cloudy pooled). Writes csv/diag_round3_compare_members.csv.
"""
import os, sys
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import Fig5_6_AppxG5_G6_Table2_TableH_WRFout_hourly_means_and_timeseries as M

csv_folder = os.path.join(os.getenv("GITHUB_PATH"), "WRF_VPRM_inComplexTopo/WRF_VPRM_post/csv/")
START, END = "2012-01-01 00:00:00", "2012-12-31 00:00:00"
RES = ["1km", "9km", "54km", "CAMS"]; COLS = ["GPP", "RECO", "NEE", "T2", "SWDOWN"]
SETS = {"published": ["topt_p10", "topt_p25", "topt_p50", "topt_p75", "topt_p90"],
        "retuned": ["topt_p10rt", "topt_p25rt", "topt_p50", "topt_p75rt", "topt_p90rt"]}
ROWS = list(M.SEASONS) + [("24d", M.ALL_MONTHS)]
out = []
for setname, tags in SETS.items():
    M.ALPS_TAGS[:] = tags
    reg = {sim: M.load_regime(sim, csv_folder, 200, START, END, RES, COLS, ref_sim=False) for sim in ("", "_cloudy")}
    pooled = [pd.concat([c, d]) for c, d in zip(reg[""]["alps"], reg["_cloudy"]["alps"])]
    for name, months in ROWS:
        for var in ("GPP", "NEE"):
            c1 = M._smean(pooled[2], f"{var}_1km", months); c54 = M._smean(pooled[2], f"{var}_54km", months)
            for i, m in ((0, "p10"), (1, "p25"), (3, "p75"), (4, "p90")):
                x1 = M._smean(pooled[i], f"{var}_1km", months); x54 = M._smean(pooled[i], f"{var}_54km", months)
                out.append(dict(set=setname, row=name, var=var, member=m,
                                ALPS_1km=c1, dpar_1km=x1 - c1, dpar_1km_pct=100 * (x1 - c1) / abs(c1),
                                dpar_54km=x54 - c54, dres54=x54 - x1, dres54_ALPS=c54 - c1,
                                combined_54_vs_ALPS1=x54 - c1, combined_pct=100 * (x54 - c1) / abs(c1)))
M.ALPS_TAGS[:] = SETS["published"]
D = pd.DataFrame(out)
D.to_csv(HERE / "csv" / "diag_round3_compare_members.csv", index=False)
pd.set_option("display.width", 250)
for var in ("GPP", "NEE"):
    print(f"\n==== {var}: dpar at 1 km in % of ALPS (published -> re-tuned)")
    p = D[D["var"] == var].pivot_table(index=["row"], columns=["member", "set"], values="dpar_1km_pct")
    print(p.reindex([r for r, _ in ROWS]).round(1).to_string())
    print(f"==== {var}: 24 d absolute (umol m-2 s-1)")
    q = D[(D["var"] == var) & (D.row == "24d")].set_index(["member", "set"])[["dpar_1km", "dpar_54km", "dres54", "dres54_ALPS", "combined_54_vs_ALPS1", "combined_pct"]]
    print(q.round(3).to_string())
