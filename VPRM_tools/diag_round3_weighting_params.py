"""
diag_round3_weighting_params.py -- round-3 weighting check, Phase 2 steps 3-4
(REPORT_weighting_check.md), read-only on the fits.

Compares the published central ALPS fits (V24: DT partitioning, sigma weight, hard-coded
T_opt, unseeded) with re-fits under other method tags (V25: NT, inverse_norm, site-mean
T_opt, seed 42). Same screening as ALPS (R2(NEE) > 0). Per class (ENF, DBF, MF, GRA, CRO)
the median over site-years (published ALPS rule) and the mean of the per-site means (V25
rule) of PAR0, lambda, alpha, beta, and the median over site-years of the unweighted
NNSE of GPP, R_eco and NEE stored in the xlsx (permetrics). Note: V24 NNSE is against
GPP_DT/RECO_DT, V25 against GPP_NT/RECO_NT, so the NNSE columns compare fits to
different targets.

    usage: python diag_round3_weighting_params.py diff_evo_V25 [more tags ...]
Writes VPRM_tools/csv_diag/diag_round3_weighting_params_<tags>.csv (new file).
"""
import glob, os, sys
import pandas as pd
from pathlib import Path
from dotenv import load_dotenv

HERE = Path(__file__).resolve().parent
load_dotenv(HERE.parent / ".env")
FLX = os.path.join(os.getenv("SCRATCH_PATH"), "DATA/Fluxnet2015/Alps")
TAGS = sys.argv[1:]
if not TAGS:
    raise SystemExit(__doc__)
OUT = HERE / "csv_diag" / f"diag_round3_weighting_params_{'_'.join(TAGS)}.csv"
if OUT.exists():
    raise SystemExit(f"{OUT} exists -- not overwriting")

P = ["PAR0", "lambd", "alpha", "beta"]
Q = ["NNSE_GPP", "NNSE_Reco", "NNSE_NEE"]
CLASSES = ["ENF", "DBF", "MF", "GRA", "CRO"]
REF = "diff_evo_V24_SW_05"

rows, keys = [], {}
for tag in [REF] + TAGS:
    fs = sorted(glob.glob(os.path.join(FLX, "FLX_*", f"*_optimized_params_old_{tag}_42.xlsx")))
    d = pd.concat([pd.read_excel(f) for f in fs], ignore_index=True)
    n_all = len(d)
    d = d[d.R2_NEE > 0]
    print(f"{tag}: {len(fs)} sites, {n_all} site-years, {len(d)} after R2(NEE) > 0")
    keys[tag] = set(zip(d.site_ID, d.Year))
    for pft in CLASSES + ["all"]:
        x = d if pft == "all" else d[d.PFT == pft]
        if x.empty:
            continue
        r = {"tag": tag, "PFT": pft, "n_sites": x.site_ID.nunique(), "n_siteyears": len(x),
             "Topt": round(float(x.Topt.median()), 2) if pft != "all" else float("nan")}
        sm = x.groupby("site_ID")[P].mean().mean()
        for p in P:
            r[f"{p}_median"] = float(x[p].median()) if pft != "all" else float("nan")
            r[f"{p}_sitemean"] = float(sm[p]) if pft != "all" else float("nan")
        r.update({q: float(x[q].median()) for q in Q})
        rows.append(r)

R = pd.DataFrame(rows)
ref = R[R.tag == REF].set_index("PFT")
VAL = [f"{p}_{a}" for p in P for a in ("median", "sitemean")]
for c in VAL + Q:
    R[f"{c}_pct"] = [100 * (v / ref.loc[p, c] - 1) for v, p in zip(R[c], R.PFT)]
# the published table is the V24 median: also give the V25 site-mean against it
for p in P:
    R[f"{p}_sitemean_vs_V24median_pct"] = [100 * (v / ref.loc[k, f"{p}_median"] - 1)
                                           for v, k in zip(R[f"{p}_sitemean"], R.PFT)]
R.to_csv(OUT, index=False)

for t in TAGS:
    print(f"screened site-years: {len(keys[REF] & keys[t])} common, "
          f"{len(keys[REF] - keys[t])} only V24, {len(keys[t] - keys[REF])} only {t}")
pd.set_option("display.width", 250)
cls = R[R.PFT != "all"]
print("\nclass values (R2(NEE) > 0): median over site-years | mean of site means")
print(cls[["tag", "PFT", "n_sites", "n_siteyears", "Topt"] + VAL].round(4).to_string(index=False))
print("\nV25 rule (site-mean) against the published V24 median, %")
print(cls[cls.tag != REF][["tag", "PFT"] + [f"{p}_sitemean_vs_V24median_pct" for p in P]]
      .round(1).to_string(index=False))
print("\nsame rule, V25 against V24, % (median | site-mean)")
print(cls[cls.tag != REF][["tag", "PFT"] + [f"{c}_pct" for c in VAL]].round(1).to_string(index=False))
print("\nmedian unweighted NNSE over site-years (% change)")
print(R[["tag", "PFT"] + Q + [f"{q}_pct" for q in Q]].round(3).to_string(index=False))
print("\nwrote", OUT)
