# Structural Estimation (`06_estimation.R`)

## Purpose

`06_estimation.R` estimates the active structural specification on the sample
created by `04_estimation_sample.R`. The stage combines an analytical demand
estimate, nonlinear wage/assignment estimation, and a bounded price-side
regression.

## Inputs and outputs

Inputs:

- `CONFIG$prep_output_dir/04_estimation_sample.rds`
- `CONFIG$prep_output_dir/seeit_bb.rds`, the committed wage starting vector
- optional `CONFIG$prep_output_dir/06_bb_warmstart.rds` for BBsolve modes

Outputs:

- `results/data/06_parameters.rds` - demand, wage, and price coefficients
- `CONFIG$prep_output_dir/06_seeit_bb_next.rds` - post-run wage vector for
  optional manual promotion on a future run

The script never overwrites the committed `seeit_bb.rds` input.

## Estimation sequence

### 1. Load and validate the estimation artifact

The saved object supplies `working_data`, `estim_matrix`, and normally
`min_wage_levels`. The script verifies that county-quarter minimum-wage rows
are unique.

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

### 5. Fit the price-side block

Using the accepted wage coefficients, the pipeline recovers gamma and fits the
remaining price-side coefficients with bounded L-BFGS-B. Minimum-wage-derived
lower bounds are applied where required.

### 6. Save the parameter table

The saved table marks demand rows with `demand = TRUE` and structural
wage/price rows with `demand = FALSE`. `07_vcov.R` and the downstream
display, inversion, validation, and counterfactual stages consume this file.

## Failure semantics

Nonzero wage-solver or L-BFGS-B convergence codes generate warnings rather than
an automatic stop. A production run must review those warnings and the saved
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
