"""
diag_round3_sitemean_towers_nnse.py (round 3, R-8c)
NNSE (unweighted, permetrics, as in Fig. S3) at the five d03 FLUXNET towers for the
WRF-driven 1 km runs (24 days, hourly), ALPS (topt_p50, class medians over site-years)
vs ALPS-sitemean (mean of per-site means). Fig4's metric helper is extended in memory by
NNSE; everything else (alignment, screening, sites) is Fig4's, via
mk_bias_percentile_sensitivity._metrics_for_tag (make_plots=False, no files touched).
Output: csv/diag_round3_sitemean_towers_nnse.csv
"""
import os, sys
from pathlib import Path
import pandas as pd
from permetrics import RegressionMetric

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import Fig4_AppxG1_G4_Table1_TableF5_F6_FLUXNET_eval as F4  # noqa: E402

_orig = F4._metrics_from


def _with_nnse(obs, mod):
    m = _orig(obs, mod)
    m["NNSE"] = RegressionMetric(obs.tolist(), mod.tolist()).get_metrics_by_list_names(["NNSE"])["NNSE"]
    return m


F4._metrics_from = _with_nnse
import mk_bias_percentile_sensitivity as MB  # noqa: E402
MB.process_location.__globals__["_metrics_from"] = _with_nnse

TAGS = {"median": "topt_p50", "sitemean": "alps_sitemean"}
rows = []
for name, tag in TAGS.items():
    m = MB._metrics_for_tag(tag, None)
    assert "NNSE" in m.index, m.index.tolist()
    for site in MB.LOCATIONS:
        for f in ("GPP", "RECO", "NEE"):
            for ch in ("ALPS", "SITE", "REF"):
                col = f"{site}_{ch}_{f}_WRF_1km"
                rows.append(dict(set=name, site=site, flux=f, channel=ch,
                                 NNSE=m.loc["NNSE", col], R2=m.loc["R2", col],
                                 MB=m.loc["MB", col], MAE=m.loc["MAE", col]))
T = pd.DataFrame(rows)
out = os.path.join(F4.CSVFOLDER, "diag_round3_sitemean_towers_nnse.csv")
T.to_csv(out, index=False)
A = T[T.channel == "ALPS"].pivot_table(index=["flux", "site"], columns="set", values="NNSE")
A["median_minus_sitemean"] = A["median"] - A["sitemean"]
print(A.round(3).to_string())
print("\nmean over the five towers\n", A.groupby("flux").mean().round(3).to_string())
R = T[(T.channel != "ALPS") & (T.set == "median")].pivot_table(index="flux", columns="channel", values="NNSE")
print("\nfor reference, SITE and DEFAULT (mean over towers)\n", R.round(3).to_string())
print("wrote", out)
