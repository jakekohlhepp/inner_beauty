# Counterfactual Solver Configuration

## Scope

The shared implementation in `utils/counterfactuals_core.R` supplies the
organization, price, and wage-market solvers used by
`13_counterfactual_prep.R` and scenarios `14` through `17`. Defaults live
in `config.R`; environment variables are optional overrides.

## Canonical defaults

| Environment variable | Default | Role |
|---|---:|---|
| `JMP_COUNTERFACTUAL_WAGE_TOL` | `0.01` | labor-clearing acceptance tolerance |
| `JMP_COUNTERFACTUAL_WAGE_SCALE` | `25` | fallback wage-coordinate unit ($/hour) when 1/\|rho\| is not supplied |
| `JMP_COUNTERFACTUAL_WAGE_SHOCK` | `1` | dollar wage shock behind the 20 and 21 substitution tables |
| `JMP_COUNTERFACTUAL_INNERTOL` | `1e-10` | organization fixed-point tolerance |
| `JMP_COUNTERFACTUAL_FIXEDPOINT_MAX_ITER` | `5000000` | organization fixed-point cap |
| `JMP_COUNTERFACTUAL_OUTERTOL` | `1e-8` | price best-response tolerance |
| `JMP_COUNTERFACTUAL_NLEQSLV_MAXIT` | `400` | nleqslv iteration cap |
| `JMP_COUNTERFACTUAL_BBSOLVE_MAXIT` | `10000` | BBsolve fallback cap |
| `JMP_COUNTERFACTUAL_BROYDEN_MAXITER` | `1000` | Broyden-polish cap |
| `JMP_COUNTERFACTUAL_PRICE_MAX_ITER` | `10000` | price iteration cap |
| `JMP_COUNTERFACTUAL_CONVERGENCE_METRIC` | `labor_weighted` | final residual metric |

These are code defaults, so a normal run requires no wrapper-specific tolerance
exports.

## Wage-market solver ladder

`counterfactual_solve_wage_market()` evaluates every candidate with explicit
residuals. Wages are measured relative to skill set 1 and can be negative, so
the solvers work in the shift-invariant coordinates of
`counterfactual_wage_coords()`: `x = (w - ref) / s`, with `ref` the starting
wage vector and `s_k = (ref_k - min(ref)) + 1/|rho|`. These coordinates are
unchanged when every wage shifts by a constant, and the scale gives each wage a
step size comparable to a log transform. The ladder is:

1. Build the primary and structured additional starts.
2. Run Broyden/dbldog `nleqslv` in these coordinates.
3. If needed, apply homotopy continuation from the starting wage anchor.
4. Try a BBsolve fallback.
5. Apply a Broyden polish.
6. Escalate to `counterfactual_full_5d_retry()`, which adds coordinate,
   alternative nleqslv, derivative-free minimization, and PSO searches.

The best finite residual is retained throughout. Solver termination codes do not
by themselves establish convergence.

## Convergence records

Each wage result records:

- `converged`
- the maximum absolute residual as `fval`
- one component per worker type as `resid_1` through
  `resid_<n_worker_types>`
- solver method and status information

With the default `labor_weighted` metric, final acceptance uses the
labor-share-weighted mean absolute residual. Before that final acceptance, the
fallback ladder still uses the maximum residual to give thin worker types a
strict opportunity to clear.

## Price solver

`counterfactual_best_response_prices()` iterates the Lambert-W best-response
map until every price changes by less than `counterfactual_outertol` or the
iteration cap is reached. It records convergence, iteration count, and
non-finite status and warns on failure. See `price_solver.md`.

## Production checks

- Treat any `converged = FALSE` cell as unresolved.
- Inspect both `fval` and component residuals, not only the weighted metric.
- Keep fixed-point and price warnings with the run logs.
- Use stable warm-start tables only when they correspond to the same parameter
  and scenario definitions.
- Override defaults only for deliberate smoke tests or documented robustness
  runs.
