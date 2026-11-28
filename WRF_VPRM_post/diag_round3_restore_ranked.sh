#!/bin/bash
# Restore the ranked percentile sets of release v0.4 (commit 3cfb19e) into the working tree,
# for the round-3 diagnostics that compare them with the re-fitted sets
# (diag_round3_{compensation,sites_members,decompose_members,tunedmembers}.py).
# The files were removed after v0.4: they are NOT the paper's sets. Do not commit them again.
set -euo pipefail
cd "$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"
for f in VPRM_tools/param_percentiles.csv WRF_VPRM_post/vprm_params_topt_p{10,25,75,90}.csv; do
  git show "3cfb19e:$f" > "$f"
  echo "restored $f (ranked, v0.4)"
done
