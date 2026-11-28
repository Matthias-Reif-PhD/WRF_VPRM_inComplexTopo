"""diag_round3_run_rt_p1090.py (round-3 preview): Fig. 7 with the re-fitted p10/p90 sets
in the two percentile bar slots instead of p25/p75 (the effect of p25/p75 is small once
PAR0 and lambda are re-fitted). The script runs unchanged except for the legend text;
the slots keep their internal keys "p25"/"p75".
Usage: OUTFOLDER=plots_r3_rt_p1090/ python diag_round3_run_rt_p1090.py"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import Fig5_6_AppxG5_G6_Table2_TableH_WRFout_hourly_means_and_timeseries as M
# slots read tagmeans[1] (lower) and tagmeans[3] (upper) against tagmeans[2] (central)
M.ALPS_TAGS[:] = ["topt_p10rt", "topt_p10rt", "topt_p50", "topt_p90rt", "topt_p90rt"]
script = HERE / "Fig7_AppxH6_H8_effects_seasonal.py"
src = script.read_text()
for a, b in ((r"^{p25}$ = p25 $-$ ALPS", r"^{p10}$ = p10 $-$ ALPS"),
             (r"^{p75}$ = p75 $-$ ALPS", r"^{p90}$ = p90 $-$ ALPS")):
    assert src.count(a) == 1, a
    src = src.replace(a, b)
sys.argv = [str(script)]
exec(compile(src, str(script), "exec"), {"__name__": "__main__", "__file__": str(script)})
