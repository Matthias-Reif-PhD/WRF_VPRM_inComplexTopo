"""diag_round3_V25DT_extra_numbers.py (round 3, read-only): exact values for the paper keys
that Table 2 / Table D2 print only rounded: domain means (ALPS V25_DT, DEFAULT), member
effects relative to the central set (24 days, clear+cloudy pooled), member Delta_res NEE 54 km,
tower ALPS mean bias of p10/central/p90, CAMS against ALPS 1 km (clear sky, 24 days)."""
import sys
import numpy as np
import pandas as pd
sys.argv = ["x"]
import Fig5_6_AppxG5_G6_Table2_TableH_WRFout_hourly_means_and_timeseries as M  # noqa: E402

RES = ["1km", "9km", "54km"]
SPAN = "2012-01-01 00:00:00_2012-12-31 00:00:00"
A = M.ALL_MONTHS


def dom(tag, sims=("", "_cloudy"), res=RES):
    mid = "REF" if tag == "REF" else f"recalc_{tag}"
    return pd.concat([M.load_domain_csv(
        f"csv/timeseries_domain_averaged_{mid}_std_topo_gt_200{s}_{SPAN}.csv", res) for s in sims])


def sm(d, col, months=A):
    return M._smean(d, col, months)


tags = ["V25_DT_p10", "V25_DT_p25", "V25_DT", "V25_DT_p75", "V25_DT_p90"]
D = {t: dom(t) for t in tags}
R = dom("REF")
c = D["V25_DT"]
print("== domain means, 24 days pooled")
for v in ("GPP", "RECO", "NEE"):
    for r in RES:
        a, d = sm(c, f"{v}_{r}"), sm(R, f"{v}_{r}")
        print(f"{v:4s} {r:5s} ALPS {a:+.4f} DEFAULT {d:+.4f} DEFAULT-ALPS {d - a:+.4f} ({100 * (d - a) / abs(d):+.1f}% of |DEFAULT|)")
print("== members, 24 days pooled, relative to central")
g0, n0 = sm(c, "GPP_1km"), sm(c, "NEE_1km")
for t in tags:
    g = sm(D[t], "GPP_1km") - g0
    n = sm(D[t], "NEE_1km") - n0
    dr = sm(D[t], "NEE_54km") - sm(D[t], "NEE_1km")
    print(f"{t:11s} dGPP {g:+.4f} ({100 * g / abs(g0):+.2f}%)  dNEE {n:+.4f} ({100 * n / abs(n0):+.2f}%)  "
          f"Delta_res NEE 54km {dr:+.4f}")
for sn, mo in M.SEASONS:
    mem = [sm(D[t], "NEE_1km", mo) - sm(c, "NEE_1km", mo) for t in tags]
    print(f"{sn}: member dNEE 1 km min {min(mem):+.4f} max {max(mem):+.4f}")
print("== CAMS (clear sky, 24 days) against ALPS 1 km")
cc = M.load_domain_csv(f"csv/timeseries_domain_averaged_recalc_V25_DT_std_topo_gt_200_{SPAN}.csv",
                       ["1km", "9km", "54km", "CAMS"])
for v in ("GPP", "RECO", "NEE"):
    a, k = sm(cc, f"{v}_1km"), sm(cc, f"{v}_CAMS")
    print(f"{v:4s} ALPS {a:+.4f} CAMS {k:+.4f} CAMS-ALPS {k - a:+.4f} ({100 * (k - a) / abs(a):+.1f}% of |ALPS|)")
print("== towers, ALPS channel, mean over five sites")
from mk_bias_percentile_sensitivity import _metrics_for_tag, LOCATIONS  # noqa: E402
for t in ("V25_DT_p10", "V25_DT", "V25_DT_p90"):
    m = _metrics_for_tag(t, None)
    for f in ("GPP", "RECO", "NEE"):
        mb = np.mean([m.loc["MB", f"{s}_ALPS_{f}_WRF_1km"] for s in LOCATIONS])
        print(f"{t:11s} {f:4s} MB {mb:+.3f}")
