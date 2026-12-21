# Structural Estimation (`06_estimation.R`)

## Purpose

`06_estimation.R` estimates the active structural specification on the sample
created by `04_estimation_sample.R`. The stage combines an analytical demand
estimate and nonlinear wage/assignment estimation. There is no price-side
regression (see "No price regression" below).

## Inputs and outputs

Inputs:

- `CONFIG$prep_output_dir/04_estimation_sample.rds`
- `CONFIG$prep_output_dir/seeit_bb.rds`, the committed wage starting vector
- optional `CONFIG$prep_output_dir/06_bb_warmstart.rds` for BBsolve modes

Outputs:

- `results/data/06_parameters.rds` - demand coefficients and wage premiums
  (123 rows)
- `CONFIG$prep_output_dir/06_seeit_bb_next.rds` - post-run wage vector for
  optional manual promotion on a future run

The script never overwrites the committed `seeit_bb.rds` input.

## Estimation sequence

### 1. Load and validate the estimation artifact

The saved object supplies `working_data` and `estim_matrix`. It also carries
`min_wage_levels`, which estimation no longer reads.

### 2. Estimate the demand block

`build_estimation_setup()` constructs the model matrices and obtains the
analytical demand estimate. Rank-aware helpers live in
`utils/estimation_pipeline.R`.

### 3. Initialize the wage block

The wage coefficients for worker types 2 through
`CONFIG$n_worker_types` are named from the model matrix and initialized from
`seeit_bb.rds`. The seed is fixed in `06_estimation.R`.

### 4. Solve the wage/assignment block

`estimate_structural_parameters()` dispatches to the configured wage solver.
The public default is:

```
JMP_WAGE_OPTIMIZER_MODE=pso
```

Other supported modes are `min_optim`, `min_optim_warm`, `nleqslv`,
`county`, and `joint`. The equilibrium, gamma inversion, caching, and solver
dispatch live in `utils/structural_solver.R`.

The post-solve ladder in `utils/wage_fallbacks.R` can apply county polishing,
Hessian-guided checks, county multistarts, repeated PSO, and optional joint
multistarts. The current defaults and exactness constraints are documented in
`structural_solver_speedups.md`.

### 5. Save the parameter table

The saved table has 123 rows: 111 demand parameters (`demand = TRUE`) and 12
wage premiums (`demand = FALSE`), four premiums relative to skill set 1 in each
of three counties. `07_vcov.R` and the downstream
display, inversion, validation, and counterfactual stages consume this file.

## No price regression

Estimation stops after the wage-premium block. Earlier versions ran a third
step, a bounded regression of markup-adjusted price on labor per customer,
county-quarter fixed effects and task mix, which recovered a base wage level
for each county-quarter plus cost shifters. That step was removed:

- The base wage level is a normalization for everything downstream. Each
  firm's labor shares sum to one, so a higher base wage raises its wage bill
  and lowers its backed-out non-labor cost (`cost_exo` in
  `13_counterfactual_prep.R`) by the same amount. Equilibrium organizations,
  prices, market shares, S-index and productivity are unchanged, and
  equilibrium wages shift one-for-one.
- The pricing equation identified the level only weakly, and the bounded
  solve had convergence problems.

Consequences for the rest of the pipeline:

- Wages are measured relative to skill set 1, whose parameter wage is zero.
  They can be negative.
- The counterfactual wage solver works in coordinates that do not change when
  every wage shifts by a constant (`counterfactual_wage_coords()` in
  `utils/counterfactuals_core.R`).
- Wage effects are reported as dollar changes (18, 19), and the substitution
  tables use a dollar wage shock (`CONFIG$counterfactual_wage_shock`, 20 and
  21). Percent wage changes are not defined without a level.

`build_estimation_setup()` still runs an auxiliary OLS of adjusted price on the
supply design. Only its row names are used, to name and order the wage-premium
parameters.

## Failure semantics

A nonzero wage-solver convergence code generates a warning rather than an
automatic stop. A production run must review those warnings and the saved
diagnostics before treating `06_parameters.rds` as final.

Reproducibility also depends on the committed starting vector matching the
current specification. A newly generated `06_seeit_bb_next.rds` is only a
candidate for a later run; promoting it is an explicit versioned decision.

## Code-reading order

1. `config.R`
2. `04_estimation_sample.R`
3. `06_estimation.R`
4. `utils/estimation_pipeline.R`
5. `utils/structural_solver.R`
6. `utils/wage_fallbacks.R`
7. `07_vcov.R`
