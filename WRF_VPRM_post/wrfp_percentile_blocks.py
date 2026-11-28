"""
wrfp_percentile_blocks.py
======================================================================
Write and check the WRF-P online percentile channels 9-13 against the
member parameter tables of this repository.

WRF-P (github.com/Matthias-Reif-PhD/WRF, branch WRF-P) holds the five
percentile calibrations in chem/chemics_init.F, subroutine
VPRM_par_initialize_percentiles, as DATA blocks vprm_table_multi_9..13
(p10, p25, p50 = ALPS, p75, p90). Rows: PAR0, -lambda, alpha, beta;
columns: ENF, DBF, MF, SHB, SAV, CRO, GRA, Others. The per-channel Topt
lives in chem/module_ghg_fluxes.F (subroutine VPRM).

Sources (built by build_member_param_csvs.py):
  p10/p25/p75/p90  vprm_params_topt_pXXrt.csv   (PAR0/lambda re-fitted)
  p50              vprm_params_topt_p50.csv     (ALPS)
  Topt             ../VPRM_tools/topt_percentiles.csv

--write  replaces PAR0 and -lambda of ENF/DBF/MF/GRA in blocks 9, 10, 12
         and 13 in place (4 decimals, column layout kept). Nothing else
         in the file is touched. WRF stores lambda NEGATIVE.
--check  parses all five blocks and the per-channel Topt back and compares
         every entry with the tables (max |diff| < 1e-6); exit code 1 on
         any mismatch.

Usage:
  python wrfp_percentile_blocks.py --write <WRF>/chem/chemics_init.F
  python wrfp_percentile_blocks.py --check <WRF>
======================================================================
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
TOPT_CSV = HERE.parent / "VPRM_tools" / "topt_percentiles.csv"
BLOCKS = {9: "p10", 10: "p25", 11: "p50", 12: "p75", 13: "p90"}
REFIT = {9, 10, 12, 13}
CLASSES = ["ENF", "DBF", "MF", "SHB", "SAV", "CRO", "GRA", "Others"]
VARIED = ["ENF", "DBF", "MF", "GRA"]
TOL = 1e-6


def member_table(pct):
    name = "vprm_params_topt_p50.csv" if pct == "p50" else f"vprm_params_topt_{pct}rt.csv"
    return pd.read_csv(HERE / name, comment="#").set_index("pft")


def expected(block):
    """4x8 matrix (PAR0, -lambda, alpha, beta) x classes for one DATA block."""
    t = member_table(BLOCKS[block])
    m = [[0.0] * 8 for _ in range(4)]
    for j, c in enumerate(CLASSES[:7]):
        m[0][j] = float(t.loc[c, "par0"])
        m[1][j] = -float(t.loc[c, "lambda"])
        m[2][j] = float(t.loc[c, "alpha"])
        m[3][j] = float(t.loc[c, "beta"])
    return m, t


def block_span(src, block):
    m = re.search(rf"^DATA vprm_table_multi_{block}\b[^\n]*\n((?:[^\n]*\n){{4}})", src, re.M)
    if m is None:
        sys.exit(f"DATA vprm_table_multi_{block} not found")
    return m.start(1), m.end(1)


NUM = re.compile(r"-?\d+\.\d+")


def parse_block(text):
    rows = text.splitlines()
    vals = [[float(x) for x in NUM.findall(r)] for r in rows]
    assert all(len(v) == 8 for v in vals), vals
    return vals


def write(path):
    src = path.read_text()
    for b in sorted(REFIT):
        m, _ = expected(b)
        s, e = block_span(src, b)
        rows = src[s:e].splitlines(keepends=True)
        for r in (0, 1):  # PAR0, -lambda
            toks = list(NUM.finditer(rows[r]))
            line = rows[r]
            for c in reversed(VARIED):  # right-to-left keeps earlier offsets valid
                j = CLASSES.index(c)
                tok = toks[j]
                new = f"{m[r][j]:.4f}"
                width = tok.end() - tok.start()
                # keep the right edge of the column: pad/trim the leading blanks
                lead = len(line[:tok.start()]) - len(line[:tok.start()].rstrip(" "))
                pad = max(1, lead + width - len(new))
                start = tok.start() - lead
                line = line[:start] + " " * pad + new + line[tok.end():]
            rows[r] = line
        src = src[:s] + "".join(rows) + src[e:]
    path.write_text(src)
    print(f"updated blocks {sorted(REFIT)} in {path}")


def check(tree):
    init = (tree / "chem" / "chemics_init.F").read_text()
    ghg = (tree / "chem" / "module_ghg_fluxes.F").read_text()
    topt = pd.read_csv(TOPT_CSV).set_index("PFT")
    worst = 0.0
    ok = True
    for b, pct in BLOCKS.items():
        s, e = block_span(init, b)
        got = parse_block(init[s:e])
        exp, t = expected(b)
        d = max(abs(got[r][j] - exp[r][j]) for r in range(4) for j in range(8))
        mt = re.search(rf"p_ebio_gee_t == p_ebio_gee_{b}\)\s*then\s*\n\s*Topt = \(/(.*?)/\)", ghg)
        tw = [float(x) for x in mt.group(1).split(",")]
        dt_tab = max(abs(tw[j] - float(t.loc[c, "t_opt"])) for j, c in enumerate(CLASSES[:7]))
        dt_pct = max(abs(tw[CLASSES.index(c)] - float(topt.loc[c, pct])) for c in VARIED)
        worst = max(worst, d)
        good = d < TOL and dt_tab < TOL and dt_pct < TOL and got[1][7] <= 0 and got[0][7] == 0
        ok &= good
        print(f"block {b:2d} ({pct}, {'re-fitted' if b in REFIT else 'ALPS'}): "
              f"max|d| params {d:.1e}, Topt vs table {dt_tab:.1e}, "
              f"Topt vs topt_percentiles.csv {dt_pct:.1e}  {'OK' if good else 'MISMATCH'}")
        print("      " + "  ".join(f"{c}: PAR0 {got[0][CLASSES.index(c)]:.4f} "
                                   f"lambda {-got[1][CLASSES.index(c)]:.4f} Topt {tw[CLASSES.index(c)]:.2f}"
                                   for c in VARIED))
    print(f"max |diff| over all 5 blocks: {worst:.1e} -> {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", type=Path, metavar="CHEMICS_INIT_F")
    g.add_argument("--check", type=Path, metavar="WRF_TREE")
    a = ap.parse_args()
    if a.write:
        write(a.write)
    else:
        sys.exit(0 if check(a.check) else 1)
