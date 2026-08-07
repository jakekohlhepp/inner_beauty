# Structural Solver Architecture

## Scope

`utils/structural_solver.R` contains the reusable organization/gamma and wage
solver layer used by structural estimation. `utils/wage_fallbacks.R` contains
the post-solve acceptance and fallback ladder.

For a candidate wage vector, the solver builds county cost matrices, solves the
entropy-regularized worker-assignment fixed point, inverts firm-level gamma to
match specialization, and evaluates worker-share moments.

## Current defaults

| Setting | Default |
|---|---|
| `JMP_WAGE_OPTIMIZER_MODE` | `pso` |
| `JMP_USE_SOLVER_WARM_STARTS` | `true` |
| `JMP_USE_STAGED_SOLVER_TOLERANCES` | `true` |
| `JMP_USE_RCPP_EQUILIBRIUM` | `false` |
| `JMP_WAGE_PSO_COUNTY_PARALLEL` | `true` |
| `JMP_WAGE_FB_L5_PARALLEL` | `true` |
| `JMP_WAGE_FB_L4_POLISH_ONLY` | `false` |
| `JMP_WAGE_INTERIOR_PENALTY` | `true` |
| `JMP_WAGE_INTERIOR_PENALTY_WEIGHT` | `1` |
| `JMP_WAGE_INTERIOR_PENALTY_MIN_SHARE` | `1e-3` |

Environment variables can override these values for deliberate alternative or
smoke runs.

## Reuse and caching

The live implementation reduces repeated work by:

- precomputing row inputs used by gamma inversion;
- memoizing bisection evaluations within a root search;
- carrying safe gamma warm starts across nearby objective evaluations;
- using a row-level cache keyed by the relevant numerical inputs;
- reusing county-separable structure;
- allowing coarse staged tolerances far from the target and tight tolerances
  near accepted solutions.

Fixed-point worker-share warm starts are more path-sensitive than scalar gamma
warm starts. They should remain disabled in workflows where a validation has
not established numerical equivalence.

The optional Rcpp fixed-point path is not the default; the SQUAREM path remains
the production implementation.

## Wage optimizer dispatch

`estimate_wage_parameters()` supports:

- `pso` - default county PSO search with local polishing
- `min_optim` - per-county direct minimization
- `min_optim_warm` - warm-started minimization
- `nleqslv` - per-county root finding
- `county` - per-county BBsolve
- `joint` - joint BBsolve

The dispatcher returns the selected solver's result and then applies the shared
post-solve fallback layer.

## Fallback ladder

`apply_wage_fallback_layers()` evaluates improvements with the same
bound-guarded objective used by production acceptance:

1. L1: county-level local polish.
2. L2: Hessian/eigenvalue diagnostic for weak or non-minimum solutions.
3. L3: county multistarts for flagged coordinates/counties.
4. L4: repeated PSO from an improved seed, subject to improvement and iteration
   limits.
5. L5: optional joint multistart.

Candidates are accepted only when they improve the guarded score. Checkpoints
record accepted improvements for restart and audit.

## Parallel execution and exactness

With `JMP_WAGE_PSO_COUNTY_PARALLEL=true`, supported Unix systems fork
independent county PSO solves. County-specific RNG seeding and disjoint cache
keys preserve the sequential result; the parent restores the expected cache and
RNG state.

L5 starts can also run in parallel when each start owns its solver state.
`JMP_WAGE_FB_L4_POLISH_ONLY` remains false because skipping the repeated swarm
changes cache history and is not bit-identical to a full L4 redispatch.

Keep BLAS single-threaded when process-level solver parallelism is enabled.

## Interior-share penalty

The default wage objective includes a penalty when a modeled county-worker share
falls below `wage_interior_penalty_min_share`. The configured weight scales a
log-share gap penalty. The goal is to prevent wage coordinates from becoming
numerically unidentified because a worker type is priced out of the model.

`wage_interior_penalty_terms()` and
`wage_interior_penalty_county()` implement the estimation objective. The
configuration used by `07_vcov.R` must match the estimation run so the
Murphy-Topel wage first-order condition and curvature are consistent. See
`murphy_topel_standard_errors.md`.

## Validation

Use the test suite and production diagnostics to check:

- fixed-point and gamma inversion identities;
- cache and parallel/sequential equivalence;
- fallback acceptance and deterministic seeding;
- interior-penalty value, gradient, and active-set behavior;
- final wage moments, structural bounds, and convergence codes.

Do not infer correctness from optimizer termination alone. Accepted production
artifacts require finite parameters, valid structural bounds, and documented
moment/residual diagnostics.
