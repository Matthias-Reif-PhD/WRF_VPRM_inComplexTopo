"""
diag_round3_V25_domain.py (round 3, REPORT_weighting_check.md, Phase 3 steps 3-4)
Domain-wide and tower comparison of ALPS as published (tag topt_p50: V24 fits, DT
partitioning, sigma weight, class values = median over site-years) with ALPS V25
(tag V25, built by build_param_csv_V25.py: NT, inverse_norm weight, site-mean T_opt,
class values = mean of per-site means). Same days, area and averaging as Table
par_members / Table 2 in the Fig5_6 script: 12 clear + 12 cloudy days, seasonal means
of the diurnal cycle, area of analysis std_topo > 200 m. Adapted from
diag_round3_sitemean_domain.py.

Reports for GPP, R_eco and NEE at 1, 9 and 54 km, per season and for the 24 days, for
clear-sky days, cloudy days and both pooled: ALPS, V25, DEFAULT; V25 - ALPS (abs and %
of |ALPS|); Delta_res (9/54 km - 1 km) under each set; Delta_par = DEFAULT - set at 1 km.
Then MB and MAE at the five d03 FLUXNET towers (1 km), reusing
mk_bias_percentile_sensitivity.py.
Output (new files): csv/diag_round3_V25_domain.csv, csv/diag_round3_V25_towers.csv
"""
import os, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import Fig5_6_AppxG5_G6_Table2_TableH_WRFout_hourly_means_and_timeseries as M  # noqa: E402

TAGS = {"ALPS": "topt_p50", "V25": "V25"}
# optional: python diag_round3_V25_domain.py <ref tag> <new tag> <label>; columns "ALPS"
# then hold <ref tag>, columns "V25" <new tag> (e.g. V25_DT V25 NTvsDT)
LABEL = "V25"
if len(sys.argv) == 4:
    TAGS = {"ALPS": sys.argv[1], "V25": sys.argv[2]}
    LABEL = sys.argv[3]
RES = ["1km", "9km", "54km"]
VARS = ["GPP", "RECO", "NEE"]
REGIMES = {"clear": ("",), "cloudy": ("_cloudy",), "pooled": ("", "_cloudy")}
csv_folder = os.path.join(M.GITHUB_PATH, "WRF_VPRM_inComplexTopo/WRF_VPRM_post/csv/")
OUT_D = os.path.join(csv_folder, f"diag_round3_{LABEL}_domain.csv")
OUT_T = os.path.join(csv_folder, f"diag_round3_{LABEL}_towers.csv")
for p in (OUT_D, OUT_T):
    if os.path.exists(p):
        raise SystemExit(f"{p} exists -- not overwriting")
start_date, end_date, STD_TOPO = "2012-01-01 00:00:00", "2012-12-31 00:00:00", 200


def load(name, sims):
    parts = []
    for sim in sims:
        mid = "REF" if name == "REF" else f"recalc_{name}"
        parts.append(M.load_domain_csv(
            f"{csv_folder}timeseries_domain_averaged_{mid}_std_topo_gt_{STD_TOPO}{sim}_{start_date}_{end_date}.csv",
            RES))
    return pd.concat(parts)


rows = []
for regime, sims in REGIMES.items():
    D = {k: load(t, sims) for k, t in TAGS.items()}
    D["DEFAULT"] = load("REF", sims)
    for season, months in list(M.SEASONS) + [("24d", M.ALL_MONTHS)]:
        for v in VARS:
            x = {k: {r: M._smean(D[k], f"{v}_{r}", months) for r in RES} for k in D}
            for r in RES:
                a, s, d = x["ALPS"][r], x["V25"][r], x["DEFAULT"][r]
                row = dict(regime=regime, season=season, var=v, res=r, ALPS=a, V25=s,
                           DEFAULT=d, V25_minus_ALPS=s - a,
                           V25_minus_ALPS_pct=100 * (s - a) / abs(a),
                           dpar_ALPS=d - a, dpar_V25=d - s)
                if r != "1km":
                    row.update(dres_ALPS=a - x["ALPS"]["1km"], dres_V25=s - x["V25"]["1km"],
                               dres_DEFAULT=d - x["DEFAULT"]["1km"])
                rows.append(row)
T = pd.DataFrame(rows)
T.to_csv(OUT_D, index=False)
pd.set_option("display.width", 220)
print("\n=== 24-day means and effects [umol m-2 s-1] ===")
print(T[T.season == "24d"].round(3).to_string(index=False))
print("\n=== reproduction check, ALPS pooled 24 d (Table 2: 1 km 3.42/2.23/-1.20, "
      "9 km 3.26/2.05/-1.20, 54 km 3.03/2.04/-0.99) ===")
print(T[(T.season == "24d") & (T.regime == "pooled")].pivot(index="res", columns="var", values="ALPS").round(2))
print("\n=== seasonal, 1 km, pooled: V25 - ALPS [%] ===")
print(T[(T.res == "1km") & (T.regime == "pooled")].pivot(index="season", columns="var",
                                                         values="V25_minus_ALPS_pct").round(1))
print("wrote", OUT_D)

# ---- towers (1 km), reuse the percentile-sensitivity helpers ----
from mk_bias_percentile_sensitivity import (  # noqa: E402
    LOCATIONS, _build_model_lat_lon, _metrics_for_tag, report_bias_percentile_sensitivity)
_build_model_lat_lon()
mets = {t: _metrics_for_tag(t, None) for t in TAGS.values()}
report_bias_percentile_sensitivity(mets, LOCATIONS)
trow = []
for t, m in mets.items():
    for site in LOCATIONS:
        for f in ("GPP_WRF", "RECO_WRF", "NEE_WRF"):
            for ch in ("ALPS", "SITE", "REF"):
                col = f"{site}_{ch}_{f}_1km"
                trow.append(dict(tag=t, site=site, flux=f.split("_")[0], channel=ch,
                                 MB=m.loc["MB", col], MAE=m.loc["MAE", col]))
TT = pd.DataFrame(trow)
TT.to_csv(OUT_T, index=False)
print("\n=== towers, ALPS channel, mean over the five sites: MB (MAE) ===")
print(TT[TT.channel == "ALPS"].groupby(["tag", "flux"])[["MB", "MAE"]].mean().round(2))
print("wrote", OUT_T)
