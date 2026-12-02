"""
check_sampleday_refit.py
======================================================================
Checks of the 2012-07-27 sample day rerun with WRF-P-refit (online percentile
channels 9-13 with re-fitted PAR0/lambda).

A) online vs offline: EBIO_GEE_P*/EBIO_RES_P* of the new run against an offline
   recompute (recompute_vprm_fluxes.compute_fluxes) with the member tables
   (vprm_params_topt_p50.csv, vprm_params_topt_pXXrt.csv), driven by the run's
   own T2 and SWDOWN, on the full grid, every hour. The static VPRM input is the
   file WRF itself used: vprm_input_<d>_2012-07-26_18:00:00.nc (read at the start)
   for ALL hours of 07-27 -- validated on the v0.3 archive, where this reproduces
   the online fields to float32 precision while the day-27 file (as used by
   recompute_vprm_fluxes.py from DATA/VPRM_input) differs by up to ~1 % from hour 0.
B) new vs old: every EBIO_* field and T2/SWDOWN of the new run against the
   archived v0.3 sample day (DATA/zenodo_v0.3/WRFOUT).

Fluxes in umol m-2 s-1 (EBIO_* / 3600; GPP = -EBIO_GEE). Cells where the online
field is NaN (known Wscale/LSWI_MAX=-1 issue, see CHANGELOG_v0.3) are excluded
and counted. The offline side applies WRF's xeric Wscale edge rule (wrf_edge_rule).

Usage: python check_sampleday_refit.py [--res 54km 27km 9km 3km 1km] [--out DIR]
======================================================================
"""
import argparse
import os
import sys
from pathlib import Path

import netCDF4 as nc
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import recompute_vprm_fluxes as R  # noqa: E402

S = Path(os.getenv("SCRATCH_PATH", "/scratch/c7071034"))
NEW = S / "RUN_refit_sampleday"
OLD = S / "DATA/zenodo_v0.3/WRFOUT"
DAY = "2012-07-27"
# res -> (run dir, wrfout domain)
RUNS = {"54km": ("WRF_ALPS_54km", "d01"), "27km": ("WRF_ALPS_27km", "d01"),
        "9km": ("WRF_ALPS_9km", "d01"), "3km": ("WRF_ALPS_3km", "d01"),
        "1km": ("WRF_ALPS_3km", "d02")}
SETS = {"P10": "vprm_params_topt_p10rt.csv", "P25": "vprm_params_topt_p25rt.csv",
        "P50": "vprm_params_topt_p50.csv", "P75": "vprm_params_topt_p75rt.csv",
        "P90": "vprm_params_topt_p90rt.csv"}


def wrfout(root, res, hour):
    run, d = RUNS[res]
    base = root / run if root == NEW else root / f"WRFOUT_ALPS_{res}"
    return base / f"wrfout_{d}_{DAY}_{hour:02d}:00:00"


def vprm_file(res, hour):
    run, d = RUNS[res]
    # the auxinput15 file read at the run start (07-26 18:00) is in use all day
    return NEW / run / f"vprm_input_{d}_2012-07-26_18:00:00.nc"


def read(path, names):
    with nc.Dataset(path) as f:
        return {k: np.asarray(f.variables[k][0], dtype=np.float64).squeeze() for k in names}


def wrf_edge_rule(vin):
    """WRF (module_ghg_fluxes.F, VPRM) sets Wscale = 0 for the xeric classes SHB/GRA
    where LSWI_MAX < 1e-7; recompute_vprm_fluxes.compute_fluxes divides wherever
    LSWI_MAX - LSWI_MIN >= EPS. Mirror WRF here by setting LSWI = LSWI_MIN in those
    cells (-> Wscale = 0, GPP = 0 for that class). Affects only a few edge cells."""
    vin = dict(vin)
    lswi = vin["lswi"].copy()
    for m in (3, 6):  # SHB, GRA (0-based)
        mask = vin["lswi_max"][0, m] < 1e-7
        lswi[0, m][mask] = vin["lswi_min"][0, m][mask]
    vin["lswi"] = lswi
    return vin


def check_online_offline(res):
    params = {k: R.load_params(HERE / v) for k, v in SETS.items()}
    rows = []
    for ch, p in params.items():
        worst = {"GPP": 0.0, "RECO": 0.0, "NEE": 0.0}
        gmax = 0.0
        nnan = 0
        nbad = 0
        for h in range(24):
            v = read(wrfout(NEW, res, h), ["T2", "SWDOWN", f"EBIO_GEE_{ch}", f"EBIO_RES_{ch}"])
            vin = wrf_edge_rule(R._load_vprm_input(vprm_file(res, h), trim=False))
            gpp, reco, nee = R.compute_fluxes(v["SWDOWN"], v["T2"] - 273.15, vin, p)
            on_gpp = -v[f"EBIO_GEE_{ch}"] / 3600.0
            on_reco = v[f"EBIO_RES_{ch}"] / 3600.0
            on = {"GPP": on_gpp, "RECO": on_reco, "NEE": on_reco - on_gpp}
            off = {"GPP": gpp, "RECO": reco, "NEE": nee}
            ok = np.isfinite(on["GPP"]) & np.isfinite(on["RECO"])
            nnan = max(nnan, int((~ok).sum()))
            for k in worst:
                worst[k] = max(worst[k], float(np.max(np.abs(on[k][ok] - off[k][ok]))))
            nbad = max(nbad, int((np.abs(on["GPP"][ok] - off["GPP"][ok]) > 1e-3).sum()))
            gmax = max(gmax, float(np.max(np.abs(gpp[ok]))))
        rows.append({"res": res, "channel": f"EBIO_*_{ch}", "params": SETS[ch],
                     "max|dGPP|": worst["GPP"], "max|dRECO|": worst["RECO"],
                     "max|dNEE|": worst["NEE"], "max|GPP|": gmax,
                     "max|dGPP|/max|GPP| %": 100 * worst["GPP"] / gmax if gmax else np.nan,
                     "cells |dGPP|>1e-3 (max/hour)": nbad, "cells": int(gpp.size),
                     "NaN cells (max/hour)": nnan})
    return rows


def check_new_vs_old(res):
    with nc.Dataset(wrfout(NEW, res, 12)) as f:
        names = [k for k in f.variables if k.startswith("EBIO")] + ["T2", "SWDOWN"]
    rows = []
    for k in names:
        ident = True
        dmax = 0.0
        vmax = 0.0
        for h in range(24):
            a = read(wrfout(NEW, res, h), [k])[k]
            b = read(wrfout(OLD, res, h), [k])[k]
            ident &= bool(np.array_equal(a, b, equal_nan=True))
            ok = np.isfinite(a) & np.isfinite(b)
            if ok.any():
                dmax = max(dmax, float(np.max(np.abs(a[ok] - b[ok]))))
                vmax = max(vmax, float(np.max(np.abs(b[ok]))))
        rows.append({"res": res, "variable": k, "bit-identical (24 h)": ident,
                     "max|new-old|": dmax, "max|old|": vmax,
                     "rel %": 100 * dmax / vmax if vmax else 0.0})
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--res", nargs="+", default=list(RUNS))
    ap.add_argument("--out", default=str(NEW))
    a = ap.parse_args()
    A, B = [], []
    for res in a.res:
        A += check_online_offline(res)
        B += check_new_vs_old(res)
    pd.set_option("display.width", 200)
    A, B = pd.DataFrame(A), pd.DataFrame(B)
    print("A) online channels vs offline recompute [umol m-2 s-1]\n", A.to_string(index=False))
    print("\nB) new run vs archived v0.3 sample day\n", B.to_string(index=False))
    tag = "_".join(a.res)
    A.to_csv(Path(a.out) / f"check_online_offline_{tag}.csv", index=False)
    B.to_csv(Path(a.out) / f"check_new_vs_old_{tag}.csv", index=False)
