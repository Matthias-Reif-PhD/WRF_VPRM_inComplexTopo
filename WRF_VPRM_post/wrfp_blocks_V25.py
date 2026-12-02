"""
wrfp_blocks_V25.py (round 3)
======================================================================
Write and check the WRF-P online percentile channels 9-13 for calibration V25
(adapted from wrfp_percentile_blocks.py, which does the same for V24).

chem/chemics_init.F, subroutine VPRM_par_initialize_percentiles: DATA blocks
vprm_table_multi_9..13 (p10, p25, central, p75, p90); rows PAR0, -lambda, alpha,
beta; columns ENF, DBF, MF, SHB, SAV, CRO, GRA, Others. Per-channel T_opt:
chem/module_ghg_fluxes.F, subroutine VPRM, CASE 'VPRM_table_MULTI'.

Sources:
  central (block 11)        vprm_params_V25.csv       (build_param_csv_V25.py)
  p10/p25/p75/p90 (9/10/12/13) vprm_params_V25_pXX.csv (build_member_param_csvs_V25.py)

V25 changes all four rows of the seven classes (alpha, beta and CRO now come from
the V25 central fit), and T_opt of the central channel 11 (mean of site means).

--write <tree>  rewrites the 4 data lines of blocks 9-13 and the T_opt line of
                channels 9-13 (all from the tables, 4 decimals for the data,
                2 for T_opt); nothing else in either file is touched.
--check <tree>  parses all five blocks and T_opt back and compares with the
                tables (max |diff| < 1e-6); exit code 1 on any mismatch.
======================================================================
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
import os
CALIB = os.getenv("VPRM_CALIB", "V25_DT")  # V25 (NT) or V25_DT (round 3, DT targets)
BLOCKS = {9: "p10", 10: "p25", 11: "central", 12: "p75", 13: "p90"}
CLASSES = ["ENF", "DBF", "MF", "SHB", "SAV", "CRO", "GRA", "Others"]
LABEL = {9: "p10", 10: "p25", 11: f"central ({CALIB}, mean of site means)", 12: "p75", 13: "p90"}
TOL = 1e-6
NUM = re.compile(r"-?\d+\.\d+")


def table(b):
    name = f"vprm_params_{CALIB}.csv" if b == 11 else f"vprm_params_{CALIB}_{BLOCKS[b]}.csv"
    return pd.read_csv(HERE / name, comment="#").set_index("pft")


def expected(b):
    t = table(b)
    m = [[0.0] * 8 for _ in range(4)]
    for j, c in enumerate(CLASSES[:7]):
        m[0][j] = float(t.loc[c, "par0"])
        m[1][j] = -float(t.loc[c, "lambda"])
        m[2][j] = float(t.loc[c, "alpha"])
        m[3][j] = float(t.loc[c, "beta"])
    topt = [round(float(t.loc[c, "t_opt"]), 2) for c in CLASSES[:7]] + [0.0]
    return m, topt


def block_re(b):
    return re.compile(rf"^(DATA vprm_table_multi_{b}\b)([^\n]*)\n((?:[^\n]*\n){{4}})", re.M)


def topt_re(b):
    return re.compile(rf"(p_ebio_gee_t == p_ebio_gee_{b}\)\s*then\s*\n\s*Topt = \(/)(.*?)(/\)[^\n]*)")


def write(tree):
    fi, fg = tree / "chem" / "chemics_init.F", tree / "chem" / "module_ghg_fluxes.F"
    init, ghg = fi.read_text(), fg.read_text()
    for b in BLOCKS:
        m, topt = expected(b)
        lines = []
        for r in range(4):
            vals = ",".join(f"{v:10.4f}" for v in m[r])
            lines.append(("     /" if r == 0 else "      ") + vals + (", &\n" if r < 3 else " /\n"))
        rx = block_re(b)
        assert len(rx.findall(init)) == 1, b
        init = rx.sub(lambda mm: f"{mm.group(1)} &     ! Topt-percentile ensemble member {LABEL[b]}\n"
                      + "".join(lines), init)
        tx = topt_re(b)
        assert len(tx.findall(ghg)) == 1, b
        tw = ", ".join(f"{v:.2f}" for v in topt[:7]) + ", 0.000"
        ghg = tx.sub(lambda mm: mm.group(1) + tw
                     + f"/) !cmr: Topt-percentile ensemble member {LABEL[b]}", ghg)
    init = init.replace("!   p10/p25/p75/p90: vprm_params_topt_p{10,25,75,90}rt.csv; p50 (ALPS): vprm_params_topt_p50.csv",
                        "!   V25 (round 3): p10/p25/p75/p90: vprm_params_V25_p{10,25,75,90}.csv; central (ALPS):\n"
                        "!   vprm_params_V25.csv -- NT partitioning, inverse_norm NNSE weight, class values =\n"
                        "!   mean of per-site means; written by wrfp_blocks_V25.py. (V24: vprm_params_topt_pXXrt.csv)")
    if CALIB != "V25":  # a tree already written for V25 carries the V25 comment
        v25 = ("!   V25 (round 3): p10/p25/p75/p90: vprm_params_V25_p{10,25,75,90}.csv; central (ALPS):\n"
               "!   vprm_params_V25.csv -- NT partitioning, inverse_norm NNSE weight, class values =\n"
               "!   mean of per-site means; written by wrfp_blocks_V25.py. (V24: vprm_params_topt_pXXrt.csv)")
        assert init.count(v25) == 1, "V25 comment not found"
        init = init.replace(v25,
            f"!   {CALIB} (round 3): p10/p25/p75/p90: vprm_params_{CALIB}_p{{10,25,75,90}}.csv; central (ALPS):\n"
            f"!   vprm_params_{CALIB}.csv -- DT partitioning, inverse_norm NNSE weight, class values =\n"
            "!   mean of per-site means; written by wrfp_blocks_V25.py (VPRM_CALIB). (V24: vprm_params_topt_pXXrt.csv)")
    fi.write_text(init)
    fg.write_text(ghg)
    print(f"updated blocks 9-13 in {fi} and channel T_opt 9-13 in {fg}")


def check(tree):
    init = (tree / "chem" / "chemics_init.F").read_text()
    ghg = (tree / "chem" / "module_ghg_fluxes.F").read_text()
    ok, worst = True, 0.0
    for b in BLOCKS:
        m, topt = expected(b)
        mm = block_re(b).search(init)
        got = [[float(x) for x in NUM.findall(r)] for r in mm.group(3).splitlines()]
        assert all(len(g) == 8 for g in got), got
        d = max(abs(got[r][j] - m[r][j]) for r in range(4) for j in range(8))
        tw = [float(x) for x in topt_re(b).search(ghg).group(2).split(",")]
        dt = max(abs(tw[j] - topt[j]) for j in range(8))
        good = d < TOL and dt < TOL and got[1][7] <= 0 and got[0][7] == 0
        ok &= good
        worst = max(worst, d, dt)
        print(f"block {b:2d} ({BLOCKS[b]}): max|d| params {d:.1e}, T_opt {dt:.1e}  {'OK' if good else 'MISMATCH'}")
        print("      " + "  ".join(f"{c}: PAR0 {got[0][j]:.4f} lambda {-got[1][j]:.4f} "
                                   f"alpha {got[2][j]:.4f} beta {got[3][j]:.4f} Topt {tw[j]:.2f}"
                                   for j, c in enumerate(CLASSES[:7]) if c not in ("SHB", "SAV")))
    print(f"max |diff| over all 5 blocks: {worst:.1e} -> {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", type=Path, metavar="WRF_TREE")
    g.add_argument("--check", type=Path, metavar="WRF_TREE")
    a = ap.parse_args()
    if a.write:
        write(a.write)
    else:
        sys.exit(0 if check(a.check) else 1)
