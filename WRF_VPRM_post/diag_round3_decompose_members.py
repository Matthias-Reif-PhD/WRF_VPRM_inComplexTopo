# Reads the ranked percentile sets of v0.4, removed after v0.4 (vprm_params_topt_pXX.csv /
# param_percentiles.csv). Restore them first: WRF_VPRM_post/diag_round3_restore_ranked.sh
"""
diag_round3_decompose_members.py -- round-3 check: which parameter causes the GPP
effect of the four Topt-percentile parameter sets?

The published sets (vprm_params_topt_pXX.csv) take Topt, PAR0 and lambda at the same
percentile of their per-site means (each ranked separately); the re-tuned sets
(vprm_params_topt_pXXrt.csv) take PAR0/lambda re-fitted with Topt fixed at the
percentile (ENF, DBF, GRA; MF central). Per vegetation class m the GPP is
    GPP_m = lambda_m * Tscale(T2; Topt_m) * SW/(1 + SW/PAR0_m) * max(0, W*P*EVI*vegfra),
so lambda is an exact factor and only the (Topt, PAR0) pairs need the grid. This
script accumulates, for the 1 km area of analysis (LANDMASK = 1, VAR >= 200 m) and the
12 clear + 12 cloudy days, the time mean of the area mean of
    S_m[Topt, PAR0] = Tscale * rad * max(0, W*P*EVI*vegfra)          (lambda = 1)
for ENF, DBF, MF and GRA, Topt in {central, p10, p25, p75, p90} and PAR0 in
{central, published pXX, re-tuned pXX}, plus the GPP of the unchanged classes.
Any member, single-parameter swap or hybrid follows as
    GPP = sum_m lambda_m * S_m[Topt_m, PAR0_m] + GPP_other.
Same area, days and averaging as diag_round3_tunedmembers.py (which reproduces the
published -17.7/-8.3/+15.1/+19.5 %); a spot check against recompute_vprm_fluxes.py
is printed.

Usage:  python diag_round3_decompose_members.py -t ""        (clear days)
        python diag_round3_decompose_members.py -t _cloudy   (cloudy days)
        python diag_round3_decompose_members.py --combine    (tables from both)
"""
import argparse, glob, itertools, os, sys
from collections import defaultdict
from datetime import datetime
from math import factorial
from pathlib import Path
import numpy as np, pandas as pd, netCDF4 as nc
from dotenv import load_dotenv
ROOT = Path(__file__).resolve().parents[1]
load_dotenv(ROOT / ".env")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from recompute_vprm_fluxes import compute_fluxes, load_params, _load_vprm_input  # noqa
SCRATCH = os.getenv("SCRATCH_PATH"); HERE = Path(__file__).resolve().parent
EPS = 1e-7
RECO_ALPS = 2.228845905504036  # 24-day 1 km R_eco, identical in all sets (diag_round3_tunedmembers.csv)
PCTS = ["p10", "p25", "p75", "p90"]
VAR_M = {"ENF": 0, "DBF": 1, "MF": 2, "GRA": 6}           # varied classes (m = veg_id - 1)
C = load_params(HERE / "vprm_params_topt_p50.csv")
PUB = {p: load_params(HERE / f"vprm_params_topt_{p}.csv") for p in PCTS}
RT = {p: load_params(HERE / f"vprm_params_topt_{p}rt.csv") for p in PCTS}
TKEYS = ["c"] + PCTS
PKEYS = ["c"] + [f"pub_{p}" for p in PCTS] + [f"rt_{p}" for p in PCTS]
CEN = ("c", "c", "c")


def topt_of(cls, key):
    m = VAR_M[cls]
    return C["t_opt"][m] if key == "c" else PUB[key]["t_opt"][m]


def _tab(cls, key, name):
    m = VAR_M[cls]
    if key == "c":
        return C[name][m]
    src, p = key.split("_")
    return (PUB if src == "pub" else RT)[p][name][m]


def par0_of(cls, key):
    return _tab(cls, key, "par0")


def lam_of(cls, key):
    return _tab(cls, key, "lambda")


def published(p):
    return {cls: (p, f"pub_{p}", f"pub_{p}") for cls in VAR_M}


def retuned(p):
    ch = {cls: (p, f"rt_{p}", f"rt_{p}") for cls in VAR_M}
    ch["MF"] = CEN  # MF was not re-tuned; the rt tables keep it central
    return ch


def _tscale(T, topt, tmin, tmax):
    a1, a2, a3 = T - tmin, T - tmax, T - topt
    with np.errstate(divide="ignore", invalid="ignore"):
        ts = np.where((a1 < 0) | (a2 > 0), 0.0, a1 * a2 / (a1 * a2 - a3 ** 2))
    ts = np.nan_to_num(ts, nan=0.0, posinf=0.0, neginf=0.0)
    return np.where(ts < 0, 0.0, ts)


def _base(vin, m, aoa):
    """max(0, Wscale * Pscale * EVI * vegfra) of class m at the AoA points (as compute_fluxes)."""
    vf = vin["vegfra"][0, m]; vf = np.where(np.isnan(vf) | (vf < EPS), 0.0, vf)
    lswi, lmin, lmax = vin["lswi"][0, m], vin["lswi_min"][0, m], vin["lswi_max"][0, m]
    evi, emin, emax = vin["evi"][0, m], vin["evi_min"][0, m], vin["evi_max"][0, m]
    if m == 3 or m == 6:
        num, den = lswi - lmin, lmax - lmin
        w = np.divide(num, den, out=np.zeros_like(num), where=den >= EPS)
    else:
        w = (1.0 + lswi) / (1.0 + lmax)
    w[np.isnan(w)] = 0.0
    if m == 0:
        ps = np.ones_like(w)
    elif m == 4 or m == 6:
        ps = (1.0 + lswi) / 2.0
    else:
        ps = np.where(evi >= emin + 0.55 * (emax - emin), 1.0, (1.0 + lswi) / 2.0)
    ps = np.nan_to_num(ps, nan=0.0)
    return np.maximum(w * ps * evi * vf, 0.0)[aoa]


def _fact_gpp(choice, Ta, Sa, base, other_mean, n_aoa):
    s = other_mean
    for cls, m in VAR_M.items():
        tk, pk, lk = choice.get(cls, CEN)
        tsc = _tscale(Ta, topt_of(cls, tk), C["t_min"][m], C["t_max"][m])
        rad = Sa / (1.0 + Sa / par0_of(cls, pk))
        s += lam_of(cls, lk) * float(np.sum(tsc * rad * base[cls])) / n_aoa
    return s


def accumulate(sim):
    for p in PCTS:  # Topt of the re-tuned tables equals the published one (MF: central)
        for cls, m in VAR_M.items():
            want = C["t_opt"][m] if cls == "MF" else PUB[p]["t_opt"][m]
            assert abs(RT[p]["t_opt"][m] - want) < 1e-9, (p, cls)
    path = f"{SCRATCH}/DATA/WRFOUT/WRFOUT_ALPS_1km{sim}"
    files = sorted(os.path.basename(f) for f in glob.glob(path + "/wrfout_d02*"))
    byday = defaultdict(list)
    for f in files:
        t = datetime.strptime(f.split("_")[2] + "_" + f.split("_")[3], "%Y-%m-%d_%H:%M:%S")
        if datetime(2012, 1, 1) <= t <= datetime(2012, 12, 31, 23):
            byday[t.date()].append((t, f))
    flist = [f for d in sorted(byday) if len(byday[d]) == 24 for _, f in sorted(byday[d])]
    S = {cls: np.zeros((len(TKEYS), len(PKEYS))) for cls in VAR_M}
    other = 0.0; check = defaultdict(float); cache = {}; aoa = None
    spot = {"p50": ({}, C), "pub_p10": (published("p10"), PUB["p10"]), "rt_p90": (retuned("p90"), RT["p90"])}
    for n, f in enumerate(flist):
        g = nc.Dataset(os.path.join(path, f)); sl = (0, slice(10, -10), slice(10, -10))
        T = np.asarray(g["T2"][sl], float) - 273.15; SW = np.asarray(g["SWDOWN"][sl], float)
        a = (np.asarray(g["LANDMASK"][sl]) == 1) & (np.asarray(g["VAR"][sl]) >= 200); g.close()
        if aoa is None:
            aoa = a
        assert np.array_equal(a, aoa)
        n_aoa = int(aoa.sum())
        day = f.split("_")[2]
        if day not in cache:
            vin = _load_vprm_input(f"{SCRATCH}/DATA/VPRM_input/vprm_corine_1km/vprm_input_d02_{day}_00:00:00.nc", True)
            base = {cls: _base(vin, m, aoa) for cls, m in VAR_M.items()}
            vo = dict(vin); vo["vegfra"] = vin["vegfra"].copy()
            for m in VAR_M.values():  # unchanged classes only
                vo["vegfra"][0, m] = 0.0
            cache = {day: (vin, base, vo)}
        vin, base, vo = cache[day]
        Ta, Sa = T[aoa], SW[aoa]
        Go, _, _ = compute_fluxes(SW, T, vo, C)
        om = float(np.mean(Go[aoa])); other += om
        if n % 24 == 12:  # factorisation vs full recompute at local noon of every day
            for key, (choice, P) in spot.items():
                Gf, _, _ = compute_fluxes(SW, T, vin, P)
                check[key + "_full"] += float(np.mean(Gf[aoa]))
                check[key + "_fact"] += _fact_gpp(choice, Ta, Sa, base, om, n_aoa)
        if Sa.max() <= 0:
            continue
        for cls, m in VAR_M.items():
            tsc = np.stack([_tscale(Ta, topt_of(cls, k), C["t_min"][m], C["t_max"][m]) for k in TKEYS])
            rad = np.stack([Sa / (1.0 + Sa / par0_of(cls, k)) for k in PKEYS])
            S[cls] += (tsc * base[cls]) @ rad.T / n_aoa
        if n % 48 == 0:
            print(f"{sim or '_clear'} {n}/{len(flist)}", flush=True)
    nt = len(flist)
    rows = []
    for cls in VAR_M:
        for i, tk in enumerate(TKEYS):
            for j, pk in enumerate(PKEYS):
                rows.append(dict(sim=sim or "_clear", cls=cls, topt=tk, par0=pk, S=S[cls][i, j] / nt))
    rows.append(dict(sim=sim or "_clear", cls="other", topt="c", par0="c", S=other / nt))
    out = HERE / "csv" / f"diag_round3_decompose_S{sim or '_clear'}.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print("spot check, full recompute vs factorised (sum over the checked steps):")
    for key in spot:
        print(f"  {key}: {check[key + '_full']:.8f} vs {check[key + '_fact']:.8f}")
    print("wrote", out, "timesteps", nt, flush=True)


def combine():
    D = pd.concat([pd.read_csv(HERE / "csv" / f"diag_round3_decompose_S{s}.csv") for s in ("_clear", "_cloudy")])
    S = D.groupby(["cls", "topt", "par0"]).S.mean()       # 0.5 * (clear + cloudy)
    other = S.loc[("other", "c", "c")]

    def gpp(choice, by_class=False):
        """choice: {cls: (topt_key, par0_key, lambda_key)}; missing classes central."""
        out = {cls: lam_of(cls, choice.get(cls, CEN)[2]) * S.loc[(cls,) + tuple(choice.get(cls, CEN)[:2])]
               for cls in VAR_M}
        return out if by_class else sum(out.values()) + other

    G0 = gpp({}); NEE0 = RECO_ALPS - G0

    def sw(p, T=False, P=None, L=None, mf=None):
        """Swap Topt (T=True) and/or PAR0/lambda (keys) in all four classes; mf overrides MF."""
        ch = {cls: (p if T else "c", P or "c", L or "c") for cls in VAR_M}
        if mf is not None:
            ch["MF"] = mf
        return ch

    rows = []
    for p in PCTS:
        pub, rt = f"pub_{p}", f"rt_{p}"
        defs = {
            "published (Topt, PAR0, lambda at pXX)": published(p),
            "re-fitted (ENF/DBF/GRA; MF central)": retuned(p),
            "re-fitted (ENF/DBF/GRA; MF published)": sw(p, True, rt, rt, mf=(p, pub, pub)),
            "Topt only": sw(p, True),
            "PAR0 only (published)": sw(p, False, pub),
            "lambda only (published)": sw(p, False, None, pub),
            "Topt + PAR0 (published), lambda central": sw(p, True, pub),
            "Topt + lambda (published), PAR0 central": sw(p, True, None, pub),
            "Topt + lambda (published), PAR0 re-fitted (MF PAR0 central)": sw(p, True, rt, pub, mf=(p, "c", pub)),
            "PAR0 re-fitted only": sw(p, False, rt, None, mf=CEN),
            "lambda re-fitted only": sw(p, False, None, rt, mf=CEN),
            "Topt + PAR0 re-fitted, lambda central": sw(p, True, rt, None, mf=(p, "c", "c")),
        }
        for name, ch in defs.items():
            x = gpp(ch)
            rows.append(dict(set=p, variant=name, GPP=x, dGPP_pct=100 * (x - G0) / G0,
                             dNEE_pct=100 * (G0 - x) / abs(NEE0)))
        # exact (Shapley) split of the published effect into Topt, PAR0 and lambda
        fac = ("T", "P", "L")

        def v(sub):
            return gpp(sw(p, "T" in sub, pub if "P" in sub else None, pub if "L" in sub else None))
        for f in fac:
            rest = [x for x in fac if x != f]; phi = 0.0
            for k in range(len(rest) + 1):
                for sub in itertools.combinations(rest, k):
                    w = factorial(k) * factorial(len(fac) - k - 1) / factorial(len(fac))
                    phi += w * (v(set(sub) | {f}) - v(set(sub)))
            rows.append(dict(set=p, variant=f"published, Shapley part of {f}", GPP=np.nan,
                             dGPP_pct=100 * phi / G0, dNEE_pct=-100 * phi / abs(NEE0)))
        bc_pub = gpp(published(p), by_class=True); bc0 = gpp({}, by_class=True)
        for cls in VAR_M:
            d = bc_pub[cls] - bc0[cls]
            rows.append(dict(set=p, variant=f"published, part of class {cls}", GPP=np.nan,
                             dGPP_pct=100 * d / G0, dNEE_pct=-100 * d / abs(NEE0)))
    R = pd.DataFrame(rows)
    R.to_csv(HERE / "csv" / "diag_round3_decompose_members.csv", index=False)
    pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 70)
    print(f"ALPS 24-day 1 km: GPP {G0:.6f}, R_eco {RECO_ALPS:.6f}, NEE {NEE0:.6f} umol m-2 s-1; "
          f"unchanged classes GPP {other:.4f}")
    print("class shares of ALPS GPP (%):",
          {cls: round(100 * lam_of(cls, 'c') * S.loc[(cls, 'c', 'c')] / G0, 1) for cls in VAR_M},
          "other", round(100 * other / G0, 1))
    for col in ("dGPP_pct", "dNEE_pct"):
        print(f"\n{col} relative to ALPS:")
        T = R.pivot_table(index="variant", columns="set", values=col, sort=False)[PCTS]
        print(T.round(2).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("-t", "--sim", default="")
    ap.add_argument("--combine", action="store_true")
    a = ap.parse_args()
    combine() if a.combine else accumulate(a.sim)
