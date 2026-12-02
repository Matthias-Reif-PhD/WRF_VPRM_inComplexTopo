# Prompt for Claude on LEO5: re-fitted percentile calibrations in WRF-P, and a new Zenodo sample day

Copy everything below the line into Claude Code on LEO5, started in `~/Github/WRF_VPRM_inComplexTopo`.

---

You are working on the code behind the GMD paper egusphere-2026-939 ("WRF-VPRM v0.4 … over Alpine topography"), round-3 revision.

Work in three phases and **stop for my confirmation at each gate (G1–G4)**. Never push, never create releases, and never touch Zenodo. Do not delete anything; back up before overwriting. Use slurm for anything heavier than a few minutes. Commit only when I confirm, ending each commit message with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Background (why this is needed)
The paper uses four alternative VPRM calibrations (p10, p25, p75, p90) next to the central ALPS set. Each should:
- fix T_opt at a percentile of the per-site means of its vegetation class;
- re-fit PAR0 and λ per site-year with that T_opt, the class values being medians as for ALPS;
- keep α and β of ALPS.

**The bug.** The re-fits were run in June (`…_optimized_params_old_diff_evo_V24_SW_05_pXX_42.xlsx`), but `WRF_VPRM_post/build_member_param_csvs.py` never read them. It took PAR0 and λ at the same percentile of their per-site means from the central fit, ranking each parameter separately. As a result:
- a low T_opt was paired with a low PAR0 and λ;
- the fit, by contrast, raises PAR0 and lowers λ when T_opt is lowered.

**Current state.**
- **Offline:** fixed on branch `Revision_round_3`. MF (CH-Lae) has been re-fitted as well. The re-fitted tables are:
  - `WRF_VPRM_post/vprm_params_topt_pXXrt.csv` (built by `build_member_param_csvs_retuned.py`);
  - `VPRM_tools/param_percentiles_rt.csv`.
- **Paper:** all results were recomputed offline with these tables (tags `topt_pXXrt`).
- **Background reading:** `REPORT_percentile_parameter_sets.md` (repo root) documents the bug and how to reconstruct the values.

**Still wrong:**
1. **WRF-P online channels 9–13** still hold the ranked values. They are in `chem/chemics_init.F`, subroutine `VPRM_par_initialize_percentiles`, DATA blocks `vprm_table_multi_9` (p10), `_10` (p25), `_11` (p50 = ALPS), `_12` (p75), `_13` (p90). Rows are PAR0, −λ, α, β; columns are ENF, DBF, MF, SHB, SAV, CRO, GRA, Others.
2. **The Zenodo data record** (10.5281/zenodo.24187473) contains one sample day of WRF output run online with the v0.3 code. Supplement Sect. S3.2 states that this online run reproduces the offline result. For channels 9–13 that is no longer true, so the sample day must be rerun with corrected code.

## Phase 1: find the code and the run (read-only)
1. **Find the source tree.** Determine which WRF-P source tree and commit built the v0.3/v0.4 online sample day. Candidates:
   - `/scratch/c7071034/WRF_{3km,9km,27km,54km}` (branch `vprm-topt-fix-percentile-ensemble`, commits 76948929 / 2d35c82e);
   - GitHub branch `WRF-P` of `Matthias-Reif-PhD/WRF` (Zenodo 10.5281/zenodo.24187412; percentile channels added in 7694892, head 7d93de7 per the report).
   
   Check job scripts, `namelist.input`, rsl logs, run directories and `git log` to find where the sample day was produced, its date, domain(s) and namelist, and where its output lives.
2. **Read the code.**
   - Print the current DATA blocks 9–13 from `chemics_init.F`.
   - Print the per-channel T_opt in `chem/module_ghg_fluxes.F` (about L218–226).
   - Verify the DATA blocks against the "ranked" columns of the table below, and the T_opt values against `VPRM_tools/topt_percentiles.csv`.
3. **Report and stop.** Report findings and stop. **G1: wait for my confirmation.**

## Phase 2: update the code (after G1)
1. **Create a branch.** Branch off the commit identified in Phase 1, e.g. `WRF-P-refit` in that source tree. Back up `chemics_init.F` first.
2. **Generate the DATA blocks.** Generate the new blocks programmatically from `WRF_VPRM_post/vprm_params_topt_pXXrt.csv` (remember WRF stores **−λ**).
   - Change only PAR0 and −λ of ENF, DBF, MF and GRA in blocks 9, 10, 12 and 13.
   - Block 11 (ALPS), α, β, the SHB/SAV/CRO/Others columns and all T_opt values stay as they are.
   - Write the values with the same number of decimals as the CSV (4).
3. **Verify.**
   - Write a small check script that parses the new DATA blocks back and compares them with the CSVs (max |Δ| < 1e-6).
   - Confirm that T_opt per channel equals `topt_percentiles.csv` and that block 11 is unchanged.
   - Show `git diff`.
4. **Fix the documentation in `WRF_VPRM_inComplexTopo`** (branch `Revision_round_3`, uncommitted). The intended re-fit is now the real one:
   - `VPRM_tools/README.md` (L80–81);
   - the docstring of `WRF_VPRM_post/build_member_param_csvs.py`: either point it to `build_member_param_csvs_retuned.py`, or make it call that script (propose which);
   - the header of `VPRM_tools/submit_jobs_topt_sensitivity.sh` (and `_MF.sh`).
5. **G2: wait for my confirmation** before committing anything.

### Values (class medians after the R²(NEE) > 0 screening)
PAR0 / λ, as "ranked (old, in WRF-P now) → re-fitted (new)". T_opt is unchanged.

| Set (DATA block) | Class | T_opt | PAR0 old → new | λ old → new |
|---|---|---|---|---|
| p10 (`_9`) | ENF | 13.68 | 124.4662 → 204.6165 | 0.4737 → 0.4571 |
| | DBF | 21.15 | 168.3405 → 201.2375 | 0.3066 → 0.3319 |
| | MF | 16.49 | 216.1074 → 271.7705 | 0.2137 → 0.2355 |
| | GRA | 15.34 | 200.6365 → 299.1208 | 0.7818 → 0.7504 |
| p25 (`_10`) | ENF | 14.12 | 143.5824 → 205.8954 | 0.4776 → 0.4635 |
| | DBF | 21.28 | 181.506 → 203.6801 | 0.3254 → 0.3281 |
| | MF | 17.90 | 220.9904 → 243.9505 | 0.2523 → 0.2467 |
| | GRA | 17.01 | 235.009 → 261.885 | 0.816 → 0.7939 |
| p50 (`_11`, ALPS) | ENF / DBF / MF / GRA | 16.42 / 23.94 / 19.60 / 18.56 | unchanged: 184.471 / 181.506 / 228.616 / 245.488 | unchanged: 0.501 / 0.373 / 0.266 / 0.836 |
| p75 (`_12`) | ENF | 17.45 | 234.4421 → 181.1233 | 0.5597 → 0.5205 |
| | DBF | 25.91 | 234.2737 → 168.4094 | 0.373 → 0.4057 |
| | MF | 21.65 | 257.8281 → 210.9496 | 0.2731 → 0.2901 |
| | GRA | 20.85 | 278.5043 → 232.4092 | 0.8832 → 0.9128 |
| p90 (`_13`) | ENF | 19.69 | 234.7734 → 162.659 | 0.5624 → 0.5756 |
| | DBF | 26.76 | 247.8859 → 162.8759 | 0.3964 → 0.4098 |
| | MF | 22.60 | 317.7932 → 211.6801 | 0.3037 → 0.2909 |
| | GRA | 21.21 | 299.4293 → 232.8181 | 0.9357 → 0.9185 |

The values in the CSVs are authoritative; this table is only for cross-checking.

## Phase 3: rebuild and rerun the sample day (only after G3)
1. **Compile (G3).** Describe how you will compile: which tree, a copy so the existing executables stay intact, `em_real` with chem, the same configure options as the original build (from `configure.wrf`). Wait for my confirmation, then compile via slurm.
2. **Rerun (G4).** Describe the rerun of the sample day with exactly the original setup: same date, namelist, input and boundary files, domain(s) and output variables, in a new run directory. Wait for my confirmation, then run.
3. **Check.**
   - Online channels 9–13 against an offline recompute of the same day: `WRF_VPRM_post/recompute_vprm_fluxes.py` with `vprm_params_topt_pXXrt.csv`, same grid and hours. They should agree to the printed precision (state max |Δ| for GPP and NEE per channel).
   - Channels 1–8 and 11 against the old sample day: identical or round-off only.
4. **Prepare the data-record update locally; do not upload.**
   - The new sample-day files.
   - A short changelog (what changed, which commit, why).
   - A draft of the updated record description: v0.3 → the new code version; the re-fitted percentile calibrations.
   - Put everything in `~/zenodo_staging_sampleday_refit/`, with checksums.
5. **Write `REPORT_WRFP_refit_sampleday.md`** in the repo root:
   - commits (local, unpushed);
   - the diff of the DATA blocks;
   - the check results;
   - paths of the new run and staging folder;
   - open steps for me: push, GitHub release and Zenodo versions of the WRF-P code and the data record;
   - the sentence in Supplement S3.2 and the code-availability statement that must name the new version.

Ask me whenever something is ambiguous (e.g. several candidate source trees or sample days) instead of guessing.
