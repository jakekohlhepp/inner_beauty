## compile_warm_start_wages.R
##
## Persist the best-known cleared wage vectors per (county, quarter_year) so
## 13_counterfactual_prep.R can warm-start its labor-clearing solver from
## somewhere already close to a market-clearing equilibrium. Re-run this
## script whenever a better-clearing wage vector is found.
##
## NORMALIZATION: the pipeline does not estimate a base wage level. Wages in
## 13-21 are measured relative to skill set 1's baseline parameter wage
## (parameter wages = 0 for skill set 1 plus the estimated premiums), so they
## can be negative, and a warm start must be in that same normalization, e.g.
## copied from a current 13_initial_wages.rds.

source("config.R")
source("utils/counterfactuals_core.R")
suppressPackageStartupMessages(library(data.table))

ensure_counterfactual_dirs()

warm <- data.table(
  county       = c("17031", "36061", "6037"),
  quarter_year = c(2021.2,  2021.2,  2021.2),
  ## Cleared baseline equilibrium at 2021.2 for the current estimates (06
  ## vintage of 2026-07-23, worker types as relabeled 2026-07-13), in the
  ## relative-to-skill-set-1 normalization. Source: the 13_ solve of
  ## 2026-07-24, all three counties cleared under BBsolve, |residual|_max about
  ## 1e-08 each.
  w1 = c(1.229763,   -9.538780,  -1.841191),
  w2 = c(550.113371, -22.824303, 45.971572),
  w3 = c(284.634914, 73.896167,  -0.899357),
  w4 = c(-15.180756, -28.607904, -1.566352),
  w5 = c(6.402544,   1.058173,   377.555994),
  source = c(
    "13_ BBsolve, |r|_max=1.14e-08",
    "13_ BBsolve, |r|_max=1.15e-08",
    "13_ BBsolve, |r|_max=1.63e-08"
  )
)
setkey(warm, county, quarter_year)

save_counterfactual_rds(
  warm,
  "13_warm_start_wages.rds",
  legacy_filename = NULL
)

cat("Wrote 13_warm_start_wages.rds:\n")
print(warm)
