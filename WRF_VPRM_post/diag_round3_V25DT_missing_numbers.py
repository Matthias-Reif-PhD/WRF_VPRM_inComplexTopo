"""
diag_round3_V25DT_missing_numbers.py (round 3, V25_DT copy of diag_round3_V25_missing_numbers.py, read-only on existing outputs)
Values the manuscript / response quote that REPORT_weighting_check.md does not give, for
V24 (recomputed with the same method, to check against the paper) and V25.
(PROMPT_cluster_V25_missing_numbers.md, items 1-4; item 5 is a print of the V25 tables.)

1  Day/night split of Delta_res NEE: domain-mean series (area of analysis), each hourly
   timestep classified by its own 1 km S_down (night = 0, day > 0), mean over the 12 days
   of a regime; ALPS (V24 topt_p50 / V25) and DEFAULT.
2  Single-driver swaps: csv/diag_round3_dT_weighting{,_cloudy}_linear{,_V25}.csv (the
   response used --method linear): daytime (S1_mean > 0) means of dGPP_T, dGPP_S, dGPP;
   dRECO_T / dRECO (all hours); vegetation-weighted dT 09-13 UTC.
3  First-order temperature shares: csv/dPdT_timeseries_..._1km_{recalc_topt_p50,recalc_V25,REF}
   {,_cloudy}.csv, ratio of the means over both regimes (model / real), per grid and the
   mean of the two grids. Linear-perturbation shares: per-timestep components of Fig. 11
   (DUMP_LINPERT) in csv/linpert (V24) and csv/linpert_V25 (V25), both regimes pooled,
   gross share = |mean component| / sum |mean components|.
4  Tower ranges (csv/diag_round3_V25_towers.csv) and member / seasonal values from the
   domain series of the five members.
Output (new file): csv/diag_round3_V25_missing_numbers.csv (long format).
"""
import os, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import Fig5_6_AppxG5_G6_Table2_TableH_WRFout_hourly_means_and_timeseries as M  # noqa: E402

CSV = HERE / "csv"
OUT = CSV / "diag_round3_V25DT_missing_numbers.csv"
if OUT.exists():
    raise SystemExit(f"{OUT} exists -- not overwriting")
RES = ["1km", "9km", "54km"]
SPAN = "2012-01-01 00:00:00_2012-12-31 00:00:00"
rows = []


def put(item, quantity, version, value):
    rows.append(dict(item=item, quantity=quantity, version=version, value=float(value)))


def dom(tag, sim):
    mid = "REF" if tag == "REF" else f"recalc_{tag}"
    return M.load_domain_csv(f"{CSV}/timeseries_domain_averaged_{mid}_std_topo_gt_200{sim}_{SPAN}.csv", RES)


# ---- 1 day / night split of Delta_res NEE ----
for sim, reg in (("", "clear"), ("_cloudy", "cloudy")):
    for ver, tag in (("V24", "topt_p50"), ("V25_DT", "V25_DT"), ("DEFAULT", "REF")):
        d = dom(tag, sim)
        night = d["SWDOWN_1km"] <= 0
        for r in ("9km", "54km"):
            dn = d[f"NEE_{r}"] - d["NEE_1km"]
            put(1, f"{reg} night Delta_res NEE {r}", ver, dn[night].mean())
            put(1, f"{reg} day Delta_res NEE {r}", ver, dn[~night].mean())

# ---- 2 single-driver swaps (linear mapping, as in the response) ----
for sim, reg in (("", "clear"), ("_cloudy", "cloudy")):
    for ver, suf in (("V24", ""), ("V25_DT", "_V25_DT")):
        d = pd.read_csv(CSV / f"diag_round3_dT_weighting{sim}_linear{suf}.csv", index_col=0, parse_dates=True)
        day = d.S1_mean > 0
        mid = (d.index.hour >= 9) & (d.index.hour <= 13)
        for r in ("9km", "54km"):
            for k, c in (("dGPP_T", f"dGPP_T_ALPS_{r}"), ("dGPP_S", f"dGPP_S_ALPS_{r}"), ("dGPP_total", f"dGPP_ALPS_{r}")):
                put(2, f"{reg} daytime mean {k} {r}", ver, d.loc[day, c].mean())
            put(2, f"{reg} dRECO_T share of dRECO_total {r} [%]", ver,
                100 * d[f"dRECO_T_ALPS_{r}"].mean() / d[f"dRECO_ALPS_{r}"].mean())
            put(2, f"{reg} vegetation-weighted dT 09-13 UTC {r} [K]", ver, d.loc[mid, f"dT_vegw_{r}"].mean())

# ---- 3a first-order temperature shares (dPdT) ----
for ver, tag in (("V24", "recalc_topt_p50"), ("V25_DT", "recalc_V25_DT"), ("DEFAULT", "REF")):
    d = pd.concat([pd.read_csv(CSV / f"dPdT_timeseries_{SPAN}_1km_{tag}{s}.csv", index_col=0)
                   for s in ("", "_cloudy")])
    for v, lab in (("dGPP", "GPP (T2m >= 5 C)"), ("dRECO", "R_eco")):
        sh = {r: 100 * d[f"{v}_model_mean_{r}"].mean() / d[f"{v}_real_mean_{r}"].mean() for r in ("9km", "54km")}
        for r in sh:
            put(3, f"first-order temperature share of Delta_res {lab} {r} [%]", ver, sh[r])
        put(3, f"first-order temperature share of Delta_res {lab}, mean of 9/54 km [%]", ver,
            0.5 * (sh["9km"] + sh["54km"]))

# ---- 3b linear-perturbation shares (Fig. 11 components) ----
COMP = ["dlambda", "dTscale", "dWscale", "dPscale", "dRAD", "dEVI", "Residual"]
for ver, folder in (("V24", CSV / "linpert"), ("V25_DT", CSV / "linpert_V25_DT")):
    for r in ("9km", "54km"):
        for t2, dl in (("", "all"), ("_T2ge5", "T2m>=5C")):
            d = pd.concat([pd.read_csv(folder / f"components{s}_L2_linpert_{r}-1km_2012-01-01_2012-12-31{t2}.csv",
                                       index_col=0) for s in ("", "_cloudy")])
            m = d[COMP].mean()
            g = 100 * m.abs() / m.abs().sum()
            n = 100 * m / m.sum()
            put(3, f"Y_T share of summed |contributions| {r} ({dl}) [%]", ver, g.dTscale)
            put(3, f"Y_RAD share of summed |contributions| {r} ({dl}) [%]", ver, g.dRAD)
            put(3, f"Y_T share of net Delta_res GPP {r} ({dl}) [%]", ver, n.dTscale)
            put(3, f"Delta_res GPP from components {r} ({dl})", ver, m.sum())

# ---- 4 towers, members, seasons ----
T = pd.concat([pd.read_csv(CSV / "diag_round3_V25_towers.csv"), pd.read_csv(CSV / "diag_round3_NTvsDT_towers.csv")])
T = T.drop_duplicates(["tag", "site", "flux", "channel"])
for ver, tag in (("V24", "topt_p50"), ("V25_DT", "V25_DT")):
    a = T[(T.tag == tag) & (T.channel == "ALPS")].pivot(index="site", columns="flux", values="MB")
    put(4, "tower ALPS GPP MB min", ver, a.GPP.min())
    put(4, "tower ALPS GPP MB max", ver, a.GPP.max())
    put(4, "tower ALPS R_eco MB: number of sites > 0", ver, (a.RECO > 0).sum())
    put(4, "tower ALPS NEE MB: number of sites > 0 (no overestimated uptake)", ver, (a.NEE > 0).sum())
REF = pd.concat([dom("REF", s) for s in ("", "_cloudy")])
for ver, tags in (("V24", ["topt_p10rt", "topt_p25rt", "topt_p50", "topt_p75rt", "topt_p90rt"]),
                  ("V25_DT", ["V25_DT_p10", "V25_DT_p25", "V25_DT", "V25_DT_p75", "V25_DT_p90"])):
    D = {t: pd.concat([dom(t, s) for s in ("", "_cloudy")]) for t in tags}
    c = tags[2]
    for sn, mo in list(M.SEASONS) + [("24d", M.ALL_MONTHS)]:
        cen = M._smean(D[c], "NEE_1km", mo)
        put(4, f"{sn} Delta_res NEE 54 km, ALPS central", ver, M._smean(D[c], "NEE_54km", mo) - cen)
        mem = [M._smean(D[t], "NEE_1km", mo) - cen for t in tags]
        put(4, f"{sn} member Delta_par NEE 1 km, min over p10..p90", ver, min(mem))
        put(4, f"{sn} member Delta_par NEE 1 km, max over p10..p90", ver, max(mem))
        put(4, f"{sn} member Delta_par NEE 1 km changes sign (p10 vs p90)", ver, float(mem[0] * mem[4] < 0))
        put(4, f"{sn} Delta_par R_eco 1 km (DEFAULT - ALPS)", ver,
            M._smean(REF, "RECO_1km", mo) - M._smean(D[c], "RECO_1km", mo))

R = pd.DataFrame(rows)
R.to_csv(OUT, index=False)
W = R.pivot_table(index=["item", "quantity"], columns="version", values="value", sort=False)
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 500)
print(W.round(3).to_string())
print("wrote", OUT)
