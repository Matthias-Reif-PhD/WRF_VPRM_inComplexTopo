"""
diag_round3_V25_decompose.py (round 3, Table 2 analysis)
Exact decomposition of the Table 2 difference ALPS V25 - ALPS V24 (published, tag
topt_p50) into vegetation-class contributions, from one-at-a-time swaps
(build_param_csv_V25_swaps.py, tags V25swap_<PFT>): contribution of class c =
swap_c - V24. GPP and R_eco of a class depend only on its own parameters and the domain
mean is linear in the class fractions, so the five contributions must add up to
V25 - V24 (closure checked, also per season). V25swap_topt (only T_opt of ENF/DBF/MF/GRA)
splits the GPP part into T_opt and PAR0/lambda (the latter = class sum - T_opt part;
not additive in general, so reported as an approximate split).
Same days, area of analysis and averaging as Table 2 (Fig5_6 script).
Output (new file): csv/diag_round3_V25_decompose.csv
"""
import os, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import Fig5_6_AppxG5_G6_Table2_TableH_WRFout_hourly_means_and_timeseries as M  # noqa: E402

RES = ["1km", "9km", "54km"]
VARS = ["GPP", "RECO", "NEE"]
CLASSES = ["ENF", "DBF", "MF", "GRA", "CRO"]
TAGS = {"V24": "topt_p50", "V25": "V25", **{c: f"V25swap_{c}" for c in CLASSES},
        "Topt": "V25swap_topt"}
REGIMES = {"clear": ("",), "cloudy": ("_cloudy",), "pooled": ("", "_cloudy")}
csv_folder = os.path.join(M.GITHUB_PATH, "WRF_VPRM_inComplexTopo/WRF_VPRM_post/csv/")
OUT = os.path.join(csv_folder, "diag_round3_V25_decompose.csv")
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} exists -- not overwriting")
start_date, end_date, STD_TOPO = "2012-01-01 00:00:00", "2012-12-31 00:00:00", 200


def load(tag, sims):
    return pd.concat([M.load_domain_csv(
        f"{csv_folder}timeseries_domain_averaged_recalc_{tag}_std_topo_gt_{STD_TOPO}{s}_{start_date}_{end_date}.csv",
        RES) for s in sims])


rows = []
for regime, sims in REGIMES.items():
    D = {k: load(t, sims) for k, t in TAGS.items()}
    for season, months in list(M.SEASONS) + [("24d", M.ALL_MONTHS)]:
        for v in VARS:
            x = {k: {r: M._smean(D[k], f"{v}_{r}", months) for r in RES} for k in D}
            for r in RES:
                row = dict(regime=regime, season=season, var=v, res=r,
                           V24=x["V24"][r], V25=x["V25"][r], total=x["V25"][r] - x["V24"][r])
                for c in CLASSES + ["Topt"]:
                    row[c] = x[c][r] - x["V24"][r]
                row["sum_classes"] = sum(row[c] for c in CLASSES)
                row["closure"] = row["total"] - row["sum_classes"]
                if r != "1km":  # contribution to the change of Delta_res = value(res) - value(1 km)
                    for c in CLASSES + ["total"]:
                        b = row[c] if c != "total" else row["total"]
                        b1 = [q for q in rows if q["regime"] == regime and q["season"] == season
                              and q["var"] == v and q["res"] == "1km"][0]
                        row[f"dres_{c}"] = b - b1[c]
                rows.append(row)
T = pd.DataFrame(rows)
T.to_csv(OUT, index=False)
pd.set_option("display.width", 220)
print("max |closure| (total - sum of class swaps):", float(T.closure.abs().max()))
show = ["regime", "var", "res", "V24", "V25", "total"] + CLASSES + ["Topt", "closure"]
print("\n=== 24 days: V25 - V24 and class contributions [umol m-2 s-1] ===")
print(T[T.season == "24d"][show].round(3).to_string(index=False))
print("\n=== pooled, 1 km, per season ===")
print(T[(T.regime == "pooled") & (T.res == "1km")][["season", "var", "total"] + CLASSES].round(3).to_string(index=False))
print("\n=== change of Delta_res (pooled, 24 d) by class ===")
print(T[(T.regime == "pooled") & (T.season == "24d") & (T.res != "1km")]
      [["var", "res", "dres_total"] + [f"dres_{c}" for c in CLASSES]].round(3).to_string(index=False))
print("wrote", OUT)
