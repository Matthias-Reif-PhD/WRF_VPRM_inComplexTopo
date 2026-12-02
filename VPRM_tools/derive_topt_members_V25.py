"""
derive_topt_members_V25.py (round 3)
topt_percentiles_V25.csv = topt_percentiles.csv (derive_topt_members.py) with the central
column p50 set to the V25 class T_opt (mean of the per-site means of topt_raw_persiteyear.csv,
the default T_opt dict of main_tune_VPRM.py) instead of the V24 hand-set values.
p10/p25/p75/p90 are unchanged (same per-site-mean distribution). The column keeps the name
p50 for the consumers (Fig3a, Fig3b, topt_box, Fig11); it is the central MEAN, not a median.
"""
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "topt_percentiles_V25.csv")
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} exists -- not overwriting")
raw = pd.read_csv(os.path.join(HERE, "topt_raw_persiteyear.csv"))
cen = raw.groupby(["PFT", "site"]).Topt.mean().groupby("PFT").mean().round(2)
t = pd.read_csv(os.path.join(HERE, "topt_percentiles.csv"))
V25 = {"ENF": 16.20, "DBF": 23.80, "MF": 19.60, "GRA": 18.75}  # = main_tune_VPRM.py T_opt dict
for p, v in V25.items():
    assert abs(cen[p] - v) < 0.006, (p, cen[p], v)
t["p50"] = t.PFT.map(V25)
assert ((t.p10 <= t.p25) & (t.p25 <= t.p50) & (t.p50 <= t.p75) & (t.p75 <= t.p90)).all()
t.to_csv(OUT, index=False)
print(t.to_string(index=False)); print("wrote", OUT)
