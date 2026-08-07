# Counterfactual Price Solver

## Current implementation

All counterfactual scenarios use
`counterfactual_best_response_prices()` in
`utils/counterfactuals_core.R`. The implementation is shared; scenario scripts
do not carry independent copies of the price solver.

For each market, the function iterates a closed-form Lambert-W best-response map
for the single-product logit pricing problem. Given current prices `p`,
quality/index values `Q`, marginal costs `C`, replication weights `wgt`,
and a negative price coefficient `rho`, it updates each price as

```
p_new = -1 / rho + C - W0(exp(-1 + Q + rho * C) / denominator) / rho,
```

where the denominator is the outside good plus the weighted demand indices of
the other rows.

## Inputs and output

`counterfactual_best_response_prices()` accepts:

- starting prices
- quality/index values
- marginal costs
- replication weights
- the market-specific price coefficient
- the outer convergence tolerance
- an optional diagnostic label

It returns the final price vector. The most recent status is also recorded in
`counterfactual_last_price_status$status` with:

- `converged`
- `iterations`
- `max_iter`
- `nonfinite`
- `label`

The solver warns when it reaches the cap or encounters non-finite input/output.

## Defaults and numerical safeguards

The counterfactual default is
`JMP_COUNTERFACTUAL_OUTERTOL=1e-8` with
`JMP_COUNTERFACTUAL_PRICE_MAX_ITER=10000`.

The implementation:

- evaluates exponentials through bounded log-space helpers;
- uses a stable asymptotic expansion for Lambert-W arguments beyond ordinary
  floating-point exponentiation;
- floors denominators and other positive quantities at `CONFIG$numeric_floor`;
- rejects non-finite states rather than looping indefinitely.

Tests in `tests/testthat/test_counterfactual_helpers.R` verify the Lambert-W
fixed point and non-finite failure behavior.

## Modeling scope

This is a single-product Bertrand best-response solver. `wgt` acts as a
replication/inclusive-value weight for rows that represent independently
pricing firms. It is not an ownership matrix and the solver does not internalize
cross-product profits within a multi-product owner.

Accordingly, the increased-concentration scenario changes market weights and
re-solves the same single-product pricing model. It should not be interpreted as
a general multi-product merger simulation. Supporting that model would require
an explicit ownership matrix and a different price first-order-condition map.

## Relationship to the wage solver

Every wage-residual evaluation recomputes organization choices, marginal costs,
quality, and prices. Price non-convergence therefore invalidates the associated
wage candidate even if the outer wage algorithm terminates. Production review
must retain price warnings alongside wage residual and convergence records.

See `counterfactual_tolerances.md` for the full wage-market ladder and
canonical solver defaults.
