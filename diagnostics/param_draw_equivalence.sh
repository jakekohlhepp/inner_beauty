#!/bin/bash
# Check 0 for the parameter-draw work: with every new flag unset, the edited
# 09/12/13/18 must produce exactly what the pre-edit versions produce.
#
# Usage: diagnostics/param_draw_equivalence.sh <side> <root>
#   side orig*: runs the pre-edit copies saved in <root>/orig_snapshot/
#   any other side: runs the current (edited) files in this worktree
#   EQUIV_ONLY13=1: only 13, on orig's 09/12 outputs (sides orig13c / new13c)
# Both sides run the same steps on the same inputs in <root>/equiv/<side>/:
#   09 and 12 from 06_parameters.rds (full runs, all quarters),
#   13 with JMP_COUNTERFACTUAL_BBSOLVE_MAXIT=$EQUIV_BBSOLVE_MAXIT on both sides
#      (the edit only touches code around the solver call, so a short solve is
#      enough to show the default path is unchanged),
#   18 on the worktree's existing 13-17 outputs.
# Outputs are copied to <root>/equiv/<side>/snap/ for diagnostics/param_draw_checks.R.
set -euo pipefail
side=$1
root=$2
wt=$(cd "$(dirname "$0")/.." && pwd)
snap_src=$root/orig_snapshot
d=$root/equiv/$side
: "${EQUIV_BBSOLVE_MAXIT:=50}"
# Assignment fixed-point cap for 13 on both sides (production default 5e6).
# At the parameter wages a few LA/NY salons need 1e5-4e5 SQUAREM iterations, so
# an uncapped full-panel 13 takes ~20 h; the same small cap on both sides keeps
# the comparison exact while making it fast.
: "${EQUIV_FIXEDPOINT_MAX_ITER:=10000}"

# No parameter-draw flag may leak into this run.
unset JMP_CF_FOCUS_ONLY JMP_DATA_ONLY JMP_CF13_SOLVER JMP_GAMMA_BRACKET_MIN \
      JMP_GAMMA_BRACKET_MAX JMP_IMM_TARGET_OVERRIDE JMP_CF13_SOLVE_FIXEDPOINT_MAX_ITER \
      JMP_CF13_RESID_CORES JMP_COUNTERFACTUAL_FIXEDPOINT_MAX_ITER \
      JMP_CF13_SOLVE_TIME_LIMIT_MIN JMP_DRAW_COUNTY

rm -rf "$d"
mkdir -p "$d"/results/data/counterfactuals "$d"/results/out/tables "$d"/results/out/figures \
         "$d"/analysis_final/data "$d"/analysis_final/out/tables "$d"/analysis_final/out/figures \
         "$d"/logs "$d"/snap
cd "$d"
for f in "$wt"/*.R; do ln -s "$f" .; done
for f in .Rprofile refactor_estimation.Rproj renv.lock utils mkdata renv; do ln -s "$wt/$f" .; done
for f in 09_invert_gammas.R 12_validate.R 13_counterfactual_prep.R 18_counterfactual_summary.R; do
  rm "$f"
  if [[ "$side" == orig* ]]; then cp "$snap_src/$f" .; else cp "$wt/$f" .; fi
done
md5sum 09_invert_gammas.R 12_validate.R 13_counterfactual_prep.R 18_counterfactual_summary.R > snap/script_md5.txt
echo "EQUIV_FIXEDPOINT_MAX_ITER=$EQUIV_FIXEDPOINT_MAX_ITER EQUIV_BBSOLVE_MAXIT=$EQUIV_BBSOLVE_MAXIT" > snap/settings.txt
cp "$wt"/results/data/06_parameters.rds results/data/

run() { local tag=$1; shift; local t0=$SECONDS; "$@" > "logs/$tag.log" 2>&1; echo "[equiv $side] $tag done in $((SECONDS - t0)) s"; }

# EQUIV_ONLY13=1 (side "new13"): rerun only 13 with the current files, on the
# 09/12 outputs of the orig side, so it is compared with orig's 13 on identical
# inputs. Used after a later edit to 13.
if [ "${EQUIV_ONLY13:-0}" = 1 ]; then
  cp "$root"/equiv/orig/snap/09/09_withgammas.rds "$root"/equiv/orig/snap/12/12_data_for_counterfactuals.rds results/data/
  run 13 env JMP_COUNTERFACTUAL_BBSOLVE_MAXIT="$EQUIV_BBSOLVE_MAXIT" \
    JMP_COUNTERFACTUAL_FIXEDPOINT_MAX_ITER="$EQUIV_FIXEDPOINT_MAX_ITER" \
    JMP_COUNTERFACTUAL_FALLBACK_PSO_ITER=5 JMP_COUNTERFACTUAL_FALLBACK_PSO_PARTICLES=8 \
    JMP_COUNTERFACTUAL_FALLBACK_MULTISTARTS=1 Rscript 13_counterfactual_prep.R
  mkdir -p snap/13 && cp results/data/counterfactuals/13_*.rds snap/13/
  echo "[equiv $side] 13-only rerun done"
  exit 0
fi

run 09 Rscript 09_invert_gammas.R
mkdir -p snap/09 && cp results/data/09_withgammas.rds snap/09/ && cp results/out/figures/09_* snap/09/

run 12 Rscript 12_validate.R
mkdir -p snap/12 && cp results/data/12_data_for_counterfactuals.rds snap/12/ \
  && cp results/out/tables/12_* results/out/figures/12_* snap/12/

run 13 env JMP_COUNTERFACTUAL_BBSOLVE_MAXIT="$EQUIV_BBSOLVE_MAXIT" \
    JMP_COUNTERFACTUAL_FIXEDPOINT_MAX_ITER="$EQUIV_FIXEDPOINT_MAX_ITER" \
  JMP_COUNTERFACTUAL_FALLBACK_PSO_ITER=5 JMP_COUNTERFACTUAL_FALLBACK_PSO_PARTICLES=8 \
  JMP_COUNTERFACTUAL_FALLBACK_MULTISTARTS=1 Rscript 13_counterfactual_prep.R
mkdir -p snap/13 && cp results/data/counterfactuals/13_*.rds snap/13/

# 18 on the existing (Nov 14) 13-17 outputs from the worktree.
rm -f results/data/counterfactuals/*.rds analysis_final/data/*.rds
cp "$wt"/results/data/counterfactuals/1[3-7]_*.rds results/data/counterfactuals/
run 18 Rscript 18_counterfactual_summary.R
mkdir -p snap/18 && cp results/out/tables/18_*.tex snap/18/
ls results/data/counterfactuals/ > snap/18/cf_dir_listing.txt
echo "[equiv $side] all steps done"
