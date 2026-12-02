"""
diag_round3_dT_weighting.py
==============================================
Round-3 referee diagnostics (R-11a(i), R-11c(ii)), hourly over the 12 clear-sky
or the 12 cloudy/rainy days, for 9 and 54 km against 1 km:

  * domain-mean Delta_res T2m over the area of analysis (as in Fig. 6 / Table 2)
    and the same difference weighted with the vegetated fraction and with
    dRECO/dT2m (= sum_v alpha_v f_v where R_eco is not clipped), plus the mean
    Delta T2m over mostly vegetated (sum f_v >= 0.5) and mostly unvegetated cells;
  * exact single-driver swaps on the 1 km grid (everything else at 1 km):
      dRECO_T  = R_eco(T_coarse) - R_eco(T_1km)              (temperature only)
      dRECO_LC = dRECO_total - dRECO_T                       (class fractions etc.)
      dGPP_T   = GPP(T_coarse) - GPP_1km,  dGPP_S = GPP(S_coarse) - GPP_1km,
      dGPP_rest = dGPP_total - dGPP_T - dGPP_S
    for ALPS (vprm_params_topt_p50.csv) and DEFAULT (vprm_params_default.csv).

Mapping, masks and flux engine are those of extract_dPdT_timeseries.py and
extract_wrf_domains_mean_timeseries_ensemble.py: nearest-neighbour mapping of the
coarse cells onto the 1 km grid, area of analysis = 1 km land with STD_TOPO >= 200 m,
coarse water cells excluded. All terms below are averaged over the common set of
cells (area of analysis and mapped coarse land), so that they add up exactly; the
"_tab" columns repeat the Table-2 definition (1 km mean over its own mask).

Usage (cluster): python diag_round3_dT_weighting.py -t "" | "_cloudy"
Output: $CSVFOLDER/diag_round3_dT_weighting{sim_type}.csv
"""
import argparse
import glob
import os
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import netCDF4 as nc
import numpy as np
import pandas as pd
from dotenv import load_dotenv
from scipy.interpolate import griddata

ROOT = Path(__file__).resolve().parents[1]
load_dotenv(ROOT / ".env")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from recompute_vprm_fluxes import compute_fluxes, load_params, _load_vprm_input  # noqa: E402

SCRATCH_PATH = os.getenv("SCRATCH_PATH")
CSVFOLDER = os.getenv("CSVFOLDER")
HERE = Path(__file__).resolve().parent
STD_TOPO = 200


def vin_path(res, day):
    if res == "1km":
        return os.path.join(SCRATCH_PATH, f"DATA/VPRM_input/vprm_corine_1km/vprm_input_d02_{day}_00:00:00.nc")
    return os.path.join(SCRATCH_PATH, f"DATA/VPRM_input/vprm_corine_{res}/vprm_input_d01_{day}_00:00:00.nc")


def dt_from_name(fn):
    return datetime.strptime(fn.split("_")[2] + "_" + fn.split("_")[3], "%Y-%m-%d_%H:%M:%S")


def nn_index(lat_c, lon_c, lat_f, lon_f):
    """Index of the coarse cell assigned to every fine cell (griddata 'nearest',
    identical to proj_on_finer_WRF_grid)."""
    idx = np.arange(lat_c.size, dtype=float)
    out = griddata((lat_c.flatten(), lon_c.flatten()), idx, (lat_f, lon_f), method="nearest")
    return out.astype(int)


def wmean(x, w, m):
    w = np.where(m, w, 0.0)
    s = np.nansum(w)
    return float(np.nansum(np.where(m, x, 0.0) * w) / s) if s > 0 else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-t", "--type", default="", help="'' or '_cloudy'")
    ap.add_argument("--max", type=int, default=0, help="test: process only the first N files")
    ap.add_argument("--method", default="nearest", choices=["nearest", "linear"],
                    help="mapping of the coarse fields; 'linear' as in extract_wrf_domains_mean_timeseries_ensemble.py")
    ap.add_argument("--alps-params", default="vprm_params_topt_p50.csv",
                    help="ALPS parameter table (default: published V24 central); e.g. vprm_params_V25.csv")
    ap.add_argument("--out-suffix", default="", help="appended to the output name, e.g. _V25")
    args = ap.parse_args()
    sim = args.type
    print("ALPS parameters:", args.alps_params)
    P = {"ALPS": load_params(HERE / args.alps_params),
         "DEF": load_params(HERE / "vprm_params_default.csv")}
    paths = {r: f"{SCRATCH_PATH}/DATA/WRFOUT/WRFOUT_ALPS_{r}{sim}" for r in ("1km", "9km", "54km")}

    files = sorted(os.path.basename(f) for f in glob.glob(os.path.join(paths["54km"], "wrfout_d01*")))
    by_day = defaultdict(list)
    for f in files:
        t = dt_from_name(f)
        if datetime(2012, 1, 1) <= t <= datetime(2012, 12, 31, 23):
            by_day[t.date()].append((t, f))
    flist = []
    for d in sorted(by_day):
        fs = sorted(by_day[d])
        if len(fs) == 24 and all(t.hour == i for i, (t, _) in enumerate(fs)):
            flist.extend(f for _, f in fs)
    if args.max:
        flist = flist[: args.max]
    print(f"{len(flist)} hourly files ({len(flist)//24} days) for sim '{sim}'", flush=True)

    vin_cache, idx_cache, rows = {}, {}, []
    lat_c_all, lon_c_all = {}, {}
    for f in flist:
        t = dt_from_name(f)
        day = t.strftime("%Y-%m-%d")
        g1 = nc.Dataset(os.path.join(paths["1km"], f.replace("d01", "d02")))
        sl = (0, slice(10, -10), slice(10, -10))
        T1 = np.asarray(g1["T2"][sl], float) - 273.15
        S1 = np.asarray(g1["SWDOWN"][sl], float)
        H1 = np.asarray(g1["HGT"][sl], float)
        lat_f = np.asarray(g1["XLAT"][sl]); lon_f = np.asarray(g1["XLONG"][sl])
        aoa = (np.asarray(g1["LANDMASK"][sl]) == 1) & (np.asarray(g1["VAR"][sl]) >= STD_TOPO)
        g1.close()
        k1 = ("1km", day)
        if k1 not in vin_cache:
            vin_cache[k1] = _load_vprm_input(vin_path("1km", day), True)
        v1 = vin_cache[k1]
        fveg = np.clip(np.nansum(v1["vegfra"][0, :7], axis=0), 0, None)
        F1 = {s: compute_fluxes(S1, T1, v1, P[s]) for s in P}  # (GPP, RECO, NEE)
        row = {"time": t, "S1_mean": float(np.mean(S1[aoa])), "T1_mean": float(np.mean(T1[aoa]))}
        for res in ("9km", "54km"):
            gc = nc.Dataset(os.path.join(paths[res], f))
            Tc = np.asarray(gc["T2"][0], float) - 273.15
            Sc = np.asarray(gc["SWDOWN"][0], float)
            Hc = np.asarray(gc["HGT"][0], float)
            land_c = np.asarray(gc["LANDMASK"][0]) == 1
            if res not in idx_cache:
                idx_cache[res] = nn_index(np.asarray(gc["XLAT"][0]), np.asarray(gc["XLONG"][0]), lat_f, lon_f)
                lat_c_all[res] = np.asarray(gc["XLAT"][0]); lon_c_all[res] = np.asarray(gc["XLONG"][0])
            gc.close()
            ix = idx_cache[res]
            kc = (res, day)
            if kc not in vin_cache:
                vin_cache[kc] = _load_vprm_input(vin_path(res, day), False)
            vc = vin_cache[kc]
            if args.method == "nearest":
                mp = lambda a: a.flatten()[ix]  # noqa: E731
            else:
                _ll = (lat_c_all[res].flatten(), lon_c_all[res].flatten())
                def mp(a, _ll=_ll):
                    a = np.where(land_c, np.asarray(a, float), np.nan) if a.dtype != bool else a
                    if a.dtype == bool:
                        return a.flatten()[ix]
                    return griddata(_ll, a.flatten(), (lat_f, lon_f), method="linear").reshape(lat_f.shape)
            Tm, Sm, Hm, Lm = mp(Tc), mp(Sc), mp(Hc), mp(land_c)
            if args.method == "linear":
                Lm = np.isfinite(Tm)  # as nanmean over the interpolated field
            m = aoa & Lm  # common set of cells
            dT = Tm - T1
            row[f"dT_tab_{res}"] = float(np.mean(Tm[m]) - np.mean(T1[aoa]))
            row[f"dT_{res}"] = float(np.mean(dT[m]))
            row[f"dT_vegw_{res}"] = wmean(dT, fveg, m)
            row[f"dT_veg_{res}"] = float(np.mean(dT[m & (fveg >= 0.5)]))
            row[f"dT_oth_{res}"] = float(np.mean(dT[m & (fveg < 0.5)]))
            row[f"dH_veg_{res}"] = float(np.mean((Hm - H1)[m & (fveg >= 0.5)]))
            row[f"dH_oth_{res}"] = float(np.mean((Hm - H1)[m & (fveg < 0.5)]))
            row[f"nveg_frac_{res}"] = float(np.mean(fveg[m] >= 0.5))
            for s in P:
                g1s, r1s, _ = F1[s]
                gcs, rcs, _ = compute_fluxes(Sc, Tc, vc, P[s])
                gcm, rcm = mp(gcs), mp(rcs)
                gT, rT, _ = compute_fluxes(S1, Tm, v1, P[s])      # T2m of the coarse grid only
                gS, _, _ = compute_fluxes(Sm, T1, v1, P[s])       # S-down of the coarse grid only
                # dRECO/dT2m with clipping, finite difference as in extract_dPdT
                _, rp, _ = compute_fluxes(S1, T1 + 0.5, v1, P[s])
                _, rm, _ = compute_fluxes(S1, T1 - 0.5, v1, P[s])
                drdT = (rp - rm) / 1.0
                row[f"dT_recow_{s}_{res}"] = wmean(dT, drdT, m)
                row[f"dRECO_tab_{s}_{res}"] = float(np.nanmean(rcm[m]) - np.mean(r1s[aoa]))
                row[f"dRECO_{s}_{res}"] = float(np.mean((rcm - r1s)[m]))
                row[f"dRECO_T_{s}_{res}"] = float(np.mean((rT - r1s)[m]))
                row[f"dRECO_lin_{s}_{res}"] = float(np.mean((drdT * dT)[m]))
                row[f"dGPP_tab_{s}_{res}"] = float(np.nanmean(gcm[m]) - np.mean(g1s[aoa]))
                row[f"dGPP_{s}_{res}"] = float(np.mean((gcm - g1s)[m]))
                row[f"dGPP_T_{s}_{res}"] = float(np.mean((gT - g1s)[m]))
                row[f"dGPP_S_{s}_{res}"] = float(np.mean((gS - g1s)[m]))
        rows.append(row)
        print(t, flush=True)
    df = pd.DataFrame(rows).set_index("time")
    for res in ("9km", "54km"):
        for s in P:
            df[f"dRECO_LC_{s}_{res}"] = df[f"dRECO_{s}_{res}"] - df[f"dRECO_T_{s}_{res}"]
            df[f"dGPP_rest_{s}_{res}"] = df[f"dGPP_{s}_{res}"] - df[f"dGPP_T_{s}_{res}"] - df[f"dGPP_S_{s}_{res}"]
    out = os.path.join(CSVFOLDER, f"diag_round3_dT_weighting{sim}{'_linear' if args.method == 'linear' else ''}{'_test' if args.max else ''}{args.out_suffix}.csv")
    if os.path.exists(out) and args.out_suffix:
        raise SystemExit(f"{out} exists -- not overwriting")
    df.to_csv(out)
    print("written", out)


if __name__ == "__main__":
    main()
