#!/bin/bash
# Check 0, step 18 only: runs 18_counterfactual_summary.R with every
# parameter-draw flag unset on the worktree's existing 13-17 outputs.
# Usage: diagnostics/param_draw_equivalence_18.sh <root> [new|orig]
#   new (default): the current (edited) file, into <root>/equiv/new18/snap/18
#   orig:          the pre-edit copy in <root>/orig_snapshot, into
#                  <root>/equiv/orig/snap/18 (the orig side of the comparison
#                  in diagnostics/param_draw_checks.R equiv)
set -euo pipefail
root=$1
which=${2:-new}
[ "$which" = new ] || [ "$which" = orig ]
wt=$(cd "$(dirname "$0")/.." && pwd)
d=$root/equiv/${which}18
unset JMP_CF_FOCUS_ONLY JMP_DATA_ONLY JMP_CF13_SOLVER JMP_GAMMA_BRACKET_MIN \
      JMP_GAMMA_BRACKET_MAX JMP_IMM_TARGET_OVERRIDE
rm -rf "$d"
mkdir -p "$d"/results/data/counterfactuals "$d"/results/out/tables "$d"/results/out/figures \
         "$d"/analysis_final/data "$d"/analysis_final/out/tables "$d"/analysis_final/out/figures \
         "$d"/logs "$d"/snap/18
cd "$d"
for f in "$wt"/*.R; do ln -s "$f" .; done
for f in .Rprofile refactor_estimation.Rproj renv.lock utils mkdata renv; do ln -s "$wt/$f" .; done
rm 18_counterfactual_summary.R
if [ "$which" = orig ]; then cp "$root/orig_snapshot/18_counterfactual_summary.R" .; else cp "$wt/18_counterfactual_summary.R" .; fi
md5sum 18_counterfactual_summary.R > snap/script_md5.txt
cp "$wt"/results/data/06_parameters.rds results/data/
cp "$wt"/results/data/counterfactuals/1[3-7]_*.rds results/data/counterfactuals/
Rscript 18_counterfactual_summary.R > logs/18.log 2>&1
cp results/out/tables/18_*.tex snap/18/
ls results/data/counterfactuals/ > snap/18/cf_dir_listing.txt
if [ "$which" = orig ]; then
  mkdir -p "$root/equiv/orig/snap/18" && cp snap/18/* "$root/equiv/orig/snap/18/"
  cp snap/script_md5.txt "$root/equiv/orig/snap/18_script_md5.txt"
fi
echo "[equiv ${which}18] 18 done"
