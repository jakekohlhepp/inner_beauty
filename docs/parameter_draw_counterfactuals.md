# Counterfactual Uncertainty from Parameter Draws (`23a`-`23c`)

## Purpose

The counterfactuals (14 diffusion, 15 sales tax, 16 immigration, 17 merger;
Reallocation and Reorganization) are recomputed at parameter vectors drawn from
the estimator's sampling distribution, and every entry of the two step-18
tables receives a percentile interval.

| Script | Role | Output |
|---|---|---|
| `23a_parameter_draws.R` | Draws theta ~ N(theta_hat, V) | `results/data/23_parameter_draws.rds` |
| `23b_run_draw.R` | Runs one draw for one county through 09, 12, 13, 14-17 and 18 | `<root>/results/dXXXX_c<county>.rds` |
| `23c_summarize_draws.R` | Intervals and draw accounting | `results/out/tables/23_*.tex`, `23_counterfactual_draw_summary.csv`, `results/data/23_draw_summary.rds` |

## Draws (`23a`)

- theta_hat is `results/data/06_parameters.rds`; V is
  `results/data/07_murphy_topel_vcov.rds$vcov`.
- V is clustered by salon and rank-deficient, so draws use its eigen square
  root, with round-off negative eigenvalues set to zero.
- Only the 3 demand slopes (rho), the 75 skill parameters and the 12 wage
  premiums enter the counterfactuals. The 33 county x quarter demand
  intercepts are zeroed in `13_counterfactual_prep.R`, because 13 recovers
  exogenous quality directly from shares, prices and labor. The full 123-vector
  is still drawn, so the relevant parameters keep their joint normal marginal.
- A draw with rho >= 0 in any county (flat or upward-sloping demand) is rejected
  and replaced. The rejection rate is stored in the draws file and reported by
  `23c`.
- Defaults: `JMP_N_PARAM_DRAWS=1000`, `JMP_PARAM_DRAW_SEED=20261118`.

## One county at a time (`23b`)

Each draw is run separately for each county (`JMP_DRAW_COUNTY=<fips>`). The
counties are separate markets with their own rho, skills and wage premiums, so
acceptance and rejection apply to a county-draw. `23b` gives each draw a private
folder whose `config.R` sources the project's `config.R` and keeps one county in
`CONFIG$counties`; no production script is modified. Step 09 runs on all three
counties because its data checks assert facts about the full panel, and its
output is then restricted to the county.

The immigrant skill set is fixed at the point estimate's choice and passed to
16 and 18 through `JMP_IMM_TARGET_OVERRIDE` from the `d0000` reference run, so
every draw runs the same experiment.

## Market clearing and rejection rules

Steps 13-17 use the market-clearing rule of Appendix A.16. For each skill set
the residual is log labor demand minus log labor supply. Under the default
`JMP_COUNTERFACTUAL_CONVERGENCE_METRIC=labor_weighted`, a market clears if
either the maximum absolute residual or the labor-weighted mean absolute
residual is at most 0.01. The weights are each skill set's share of the
market's target labor supply. Setting the metric to `max` requires every skill
set to meet the tolerance. The solver records the maximum absolute residual in
`fval`.

A county-draw ends in one of these categories, which `23c` reports per county:

| Outcome | Rule |
|---|---|
| Usable | The baseline in 13 clears and 14-18 complete. |
| Rejected: baseline not cleared | 13 exhausts its solver methods, or reaches the baseline solve limit (`JMP_CF13_SOLVE_TIME_LIMIT_MIN`, default 180 minutes for search and polish combined). A capped-search solution counts only after the polish confirms clearing at the production iteration cap. |
| Rejected: step 13 time limit | 13 as a whole (residual adjustment plus solve) has not finished within `JMP_DRAW_13_TIME_LIMIT_MIN` (default 360 minutes). `23b` runs 13 under GNU `timeout`, which also stops its forked solver processes. |
| Rejected: gamma cannot be inverted | 09 cannot invert gamma for a salon with a positive S-Index, so the model cannot rationalize that salon's observed specialization at the draw. Because 09 runs on all counties, such a draw is rejected in each of them. |
| Crashed | A step killed by a signal (exit status above 128) is rerun once from the same inputs. If the rerun also crashes, the county-draw ends as `crashed_<step>`. R errors (exit 1) are not rerun. |
| Unfinished after rerun | A task that reaches the scheduler wall time is rerun once with a longer wall time (listed in `<root>/reruns.txt`). The rerun's outcome is the one that counts; a rerun that leaves no result is reported in this category. |

`result$reject_reason` records `solve_time_limit`, `13_time_limit` or
`not_cleared`.

Within a usable county-draw, a counterfactual cell (counterfactual x
equilibrium) counts only if it clears. A cell that does not clear is retried
once from the draw's baseline wages plus the point-estimate counterfactual's
wage change; the better attempt is kept. `23c` reports usable/attempted counts
per cell (`23_draw_cell_validity.tex`).

## Draw-mode settings

`23b` sets the following flags. Every flag is unset in production, and check 0
below verifies that the production path is unchanged.

| Flag | Effect |
|---|---|
| `JMP_CF_FOCUS_ONLY=true` | 09 keeps only the focus quarter 2021.2 |
| `JMP_DATA_ONLY=true` | 09 and 12 skip figures; 18 saves unrounded numbers |
| `JMP_CF13_SOLVER=nleqslv` | 13's baseline uses the 14-17 wage solver |
| `JMP_CF13_SOLVE_FIXEDPOINT_MAX_ITER=100000` | assignment fixed point capped during the search, then polished at the production cap (5e6) |
| `JMP_CF13_RESID_CORES` | parallel residual adjustment (identical results) |
| `JMP_COUNTERFACTUAL_BBSOLVE_MAXIT=1000` | bounds the BBsolve fallback |
| `JMP_CF13_SOLVE_TIME_LIMIT_MIN=180` | baseline solve limit |
| `JMP_DRAW_13_TIME_LIMIT_MIN=360` | whole-step limit for 13 (read by `23b`, not by 13) |

The residual adjustment in 13 and the gamma bisection bracket in 09 keep their
production settings, because relaxing either changes point-estimate outputs.

## Interpreting the intervals

- Intervals are percentiles over usable county-draws. Failures concentrate on
  draws with extreme wage premiums, so the intervals describe a truncated
  distribution and are likely too narrow. Report the rejection rates in
  `23_draw_diagnostics.tex` alongside them.
- Percentiles are used rather than standard deviations because the outcomes
  depend on 1/rho, whose draws have heavy tails.

## Checks

`diagnostics/param_draw_checks.R <mode> <root> ...` implements the checks (see
the file header for arguments); `diagnostics/param_draw_equivalence.sh` and
`diagnostics/param_draw_equivalence_18.sh` build the two sides of check 0.

| Check | What it shows |
|---|---|
| 0 `equiv` | With the draw flags unset, 09, 12, 13 and 18 produce byte-identical outputs to their pre-edit versions |
| 1 `reference` | `d0000` in draw mode reproduces the production outputs |
| `county` | Per-county `d0000` runs equal the three-county `d0000` run |
| `timelimit` | A failing draw is stopped and rejected at a short solve limit |
| `total13` | 13 is stopped at a short whole-step limit, the county-draw is rejected, and no process is left behind |
| `crash` | A forced segfault in 13 is rerun and reproduces the uncrashed result; two forced segfaults end as `crashed_13` |
| 2 `fe` | Changing only the 33 demand intercepts changes no output |
| 3 `pilot` | Every pilot county-draw ends with a recorded outcome within budget |

## Running

Run on a Slurm cluster with BLAS threads set to 1 (see `slurm_longleaf.md`).
Long jobs should run from a frozen copy of the code: draw folders link the
project's scripts, and editing a script while a job executes it breaks the job.

1. `Rscript 23a_parameter_draws.R`
2. For each county, the reference run:
   `JMP_DRAW_ROOT=<root> JMP_DRAW_COUNTY=<fips> JMP_DRAW_KEEP=true Rscript 23b_run_draw.R 0`
3. For each county, a Slurm array over draws 1-1000:
   `JMP_DRAW_ROOT=<root> JMP_DRAW_COUNTY=<fips> Rscript 23b_run_draw.R array`
   with 4 CPUs, 16 GB and 16 hours per task, dependent on that county's
   reference run.
4. `JMP_DRAW_ROOT=<root> Rscript 23c_summarize_draws.R`
