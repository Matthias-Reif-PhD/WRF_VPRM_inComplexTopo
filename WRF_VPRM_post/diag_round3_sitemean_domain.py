"""
diag_round3_sitemean_domain.py (round 3, R-8c)
Domain-wide and tower comparison of ALPS as published (class values = median over all
site-years, tag topt_p50) with ALPS-sitemean (class values of PAR0, lambda, alpha, beta =
mean of the per-site means, as for T_opt; tag alps_sitemean, built by
build_param_csv_sitemean.py). Same days, area and averaging as Table par_members in the
Fig5_6 script: 12 clear + 12 cloudy days pooled, seasonal means of the diurnal cycle.

Reports per season and for the 24 days, for GPP, R_eco and NEE at 1, 9 and 54 km:
  ALPS, ALPS-sitemean, DEFAULT; sitemean - ALPS (abs and % of |ALPS|);
  Delta_res (9/54 km - 1 km) under both; Delta_par = DEFAULT - ALPS under both.
Then MB (MAE) at the five d03 FLUXNET towers for both tags (1 km), reusing
mk_bias_percentile_sensitivity.py.
Output: csv/diag_round3_sitemean_domain.csv, csv/diag_round3_sitemean_towers.csv
"""
import os, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import Fig5_6_AppxG5_G6_Table2_TableH_WRFout_hourly_means_and_timeseries as M  # noqa: E402

TAGS = {"ALPS": "topt_p50", "SM": "alps_sitemean"}
RES = ["1km", "9km", "54km"]
VARS = ["GPP", "RECO", "NEE"]
csv_folder = os.path.join(M.GITHUB_PATH, "WRF_VPRM_inComplexTopo/WRF_VPRM_post/csv/")
start_date, end_date, STD_TOPO = "2012-01-01 00:00:00", "2012-12-31 00:00:00", 200


def load(name):
    parts = []
    for sim in ("", "_cloudy"):
        mid = "REF" if name == "REF" else f"recalc_{name}"
        parts.append(M.load_domain_csv(
            f"{csv_folder}timeseries_domain_averaged_{mid}_std_topo_gt_{STD_TOPO}{sim}_{start_date}_{end_date}.csv",
            RES))
    return pd.concat(parts)


D = {k: load(t) for k, t in TAGS.items()}
D["DEFAULT"] = load("REF")

rows = []
for season, months in list(M.SEASONS) + [("24d", M.ALL_MONTHS)]:
    for v in VARS:
        x = {k: {r: M._smean(D[k], f"{v}_{r}", months) for r in RES} for k in D}
        for r in RES:
            a, s, d = x["ALPS"][r], x["SM"][r], x["DEFAULT"][r]
            row = dict(season=season, var=v, res=r, ALPS=a, SM=s, DEFAULT=d,
                       SM_minus_ALPS=s - a, SM_minus_ALPS_pct=100 * (s - a) / abs(a),
                       dpar_ALPS=d - a, dpar_SM=d - s)
            if r != "1km":
                row.update(dres_ALPS=a - x["ALPS"]["1km"], dres_SM=s - x["SM"]["1km"],
                           dres_DEFAULT=d - x["DEFAULT"]["1km"])
            rows.append(row)
T = pd.DataFrame(rows)
out = os.path.join(csv_folder, "diag_round3_sitemean_domain.csv")
T.to_csv(out, index=False)
pd.set_option("display.width", 200)
print("\n=== 24-day means and effects [umol m-2 s-1] ===")
print(T[T.season == "24d"].round(3).to_string(index=False))
print("\n=== seasonal, 1 km: sitemean - ALPS ===")
print(T[T.res == "1km"].pivot(index="season", columns="var", values="SM_minus_ALPS_pct").round(1))
print("wrote", out)

# ---- towers (1 km), reuse the percentile-sensitivity helpers ----
from mk_bias_percentile_sensitivity import (  # noqa: E402
    LOCATIONS, _build_model_lat_lon, _metrics_for_tag, report_bias_percentile_sensitivity)
_build_model_lat_lon()  # same lookup as the percentile script (checks the distances csv)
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
out = os.path.join(csv_folder, "diag_round3_sitemean_towers.csv")
pd.DataFrame(trow).to_csv(out, index=False)
print("wrote", out)
