# Murphy-Topel Standard Errors

## Current role

`07_vcov.R` is the active standard-error stage. It writes:

- `results/data/07_first_stage_vcov.rds` - analytical clustered 2SLS
  covariance for the demand block
- `results/data/07_murphy_topel_vcov.rds` - joint two-step covariance for the
  demand, wage, and price blocks
- `results/data/07_murphy_topel_jacobian_checkpoint.rds` - restart checkpoint
  for the expensive numerical Jacobian

`08_display_estimates.R` always uses the analytical first-stage covariance for
reported demand standard errors. The public default
`JMP_STRUCTURAL_SE_SOURCE=murphy_topel` uses the Murphy-Topel structural
standard errors for wage and free price coordinates.

## Inputs

- `CONFIG$prep_output_dir/04_estimation_sample.rds`
- `results/data/06_parameters.rds`
- the current configuration and structural-solver implementation

The penalty configuration used by `07_vcov.R` must match the configuration
used to produce `06_parameters.rds`.

## Estimating-equation system

For observation `i` and cluster `g = location_id`, the implementation stacks
three blocks:

```
g1_i(beta)        demand 2SLS score
g2_i(w; beta)     worker-share / wage moments
g3_i(p; w, beta)  price-side moments
```

The Jacobian is block lower triangular because the demand block does not depend
on wage or price parameters and the wage block does not depend on price
parameters:

```
J = [ J11   0    0  ]
    [ J21  J22   0  ]
    [ J31  J32  J33 ]
```

`assemble_triangular_mt_vcov()` propagates cluster scores through this system.
The joint covariance is the cluster outer product of the resulting influence
rows with the CR1 adjustment

```
G / (G - 1) * (N - 1) / (N - K_total).
```

The saved object also contains a cluster-only version using `G / (G - 1)`.

## Demand block

`cluster_vcov_2sls(return_scores = TRUE)` supplies the analytical demand
covariance, per-cluster scores, and influence rows. The assembled Murphy-Topel
demand block must equal that covariance after accounting for the known
small-sample-adjustment ratio. `07_vcov.R` stops if the relative deviation is
not below `1e-8`.

## Wage block and interior-share penalty

The public defaults are:

| Environment variable | Default |
|---|---:|
| `JMP_WAGE_INTERIOR_PENALTY` | `true` |
| `JMP_WAGE_INTERIOR_PENALTY_WEIGHT` | `1` |
| `JMP_WAGE_INTERIOR_PENALTY_MIN_SHARE` | `1e-3` |

When the penalty is disabled, the wage estimating equations are the raw
worker-share moments. When enabled, `07_vcov.R` uses the penalty-aware wage
first-order condition and corresponding score/Jacobian transformation. If every
penalty constraint is slack, this is a nonsingular transformation of the raw
moment system and leaves the sandwich unchanged.

The script records the active set, shares, gaps, curvature terms, and penalized
FOC norm. It stops when the as-used wage Jacobian is numerically singular.

See `structural_solver_speedups.md` for the estimation-side penalty definition
and current wage-solver defaults.

## Price block and bounds

The final structural step is a bounded least-squares problem. Free price
coordinates use the KKT/gradient system implied by the L-BFGS-B objective.
Coordinates on a lower bound are treated as fixed and receive `NA`
Murphy-Topel standard errors.

`08_display_estimates.R` replaces structural standard errors only where a
finite Murphy-Topel value is available. A bound-binding coordinate therefore
retains a legacy fallback value when one exists; otherwise it is displayed
without a fabricated standard error.

## Numerical derivatives

| Environment variable | Default | Role |
|---|---:|---|
| `JMP_MT_WORKERS` | `1` | parallel Jacobian columns |
| `JMP_MT_STEP_SCALE` | `1` | multiplier for finite-difference steps |
| `JMP_MT_STEP_CHECK` | `false` | repeat selected columns at twice the step |
| `JMP_MT_SMOKE` | `false` | run base checks and a minimal derivative subset |

`07_vcov.R` disables staged tolerances and solver warm starts in its local
configuration so derivative columns evaluate the same mapping. It also runs
faithfulness checks against the production demand, wage-moment, and
price-adjustment calculations.

## Saved object schema

`07_murphy_topel_vcov.rds` contains:

| Field | Meaning |
|---|---|
| `vcov` | full CR1-adjusted joint covariance |
| `vcov_cluster_only` | covariance with cluster-only adjustment |
| `se` | full parameter-order standard-error vector |
| `se_structural` | wage and price standard errors used by the display stage |
| `wage_summary` | estimates, total MT SEs, and first-stage propagation-only SEs |
| `blocks` | numerical Jacobians and derived block matrices |
| `wage_penalty` | penalty configuration and active-set diagnostics |
| `foc` | wage, price, and price-KKT mean diagnostics |
| `binding_price_coords` | price coordinates held on their bound |
| `steps` | numerical derivative step sizes |
| `cluster_variable` | clustering variable, `location_id` |
| `n_obs`, `n_clusters`, `k_total` | dimensions used by the sandwich |
| `adjustment` | full CR1 factor |
| `adjustment_cluster_only` | cluster-only factor |
| `beta_block_rel_dev` | demand-block validation discrepancy |
| `J_2w_condition` | raw wage Jacobian condition number |
| `J_2w_use_condition` | as-used wage-system condition number |
| `created_at` | creation timestamp |

## Running

From the project root:

```
Rscript -e 'source("renv/activate.R"); source("07_vcov.R")'
```

A production result is acceptable only after the script completes its
faithfulness, condition-number, demand-block, and saved-schema checks. Do not
quote a covariance object produced from a different parameter file or penalty
configuration.
