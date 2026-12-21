## ============================================================================
## Validation of the Murphy-Topel building blocks (07_vcov.R):
##   - cluster_vcov_2sls(return_scores = TRUE): per-cluster scores/influence
##     reproduce the sandwich exactly (vcov == adjustment * crossprod(influence))
##   - assemble_triangular_mt_vcov(): blockwise influence assembly equals the
##     brute-force joint sandwich J^{-1} S J^{-1}' of the stacked triangular
##     system on arbitrary (random) inputs.
## See docs/murphy_topel_standard_errors.md.
## ============================================================================
library(testthat); library(data.table)
if (!file.exists("config.R")) setwd(normalizePath(file.path(getwd(), "..", "..")))
suppressWarnings(suppressMessages({ source("config.R"); source("preamble.R") }))

test_that("return_scores: influence rows reproduce the clustered vcov exactly", {
  set.seed(99)
  G <- 25L; n_per <- 6L; n <- G * n_per
  cl <- rep(seq_len(G), each = n_per)
  u_g <- rnorm(G)[cl]
  z1 <- rnorm(n); x_exog <- rnorm(n)
  price <- 0.6 * z1 + 0.2 * x_exog + u_g / 2 + rnorm(n)
  y <- 2 - price + 0.5 * x_exog + u_g + rnorm(n)
  X <- cbind(1, price, x_exog); colnames(X) <- c("c", "price", "x_exog")
  Z <- cbind(1, z1, x_exog); colnames(Z) <- c("c", "z1", "x_exog")
  beta <- rank_aware_2sls(X, Z, y)

  fs <- cluster_vcov_2sls(X, Z, y, beta, cl, return_scores = TRUE)
  expect_equal(dim(fs$scores), c(G, ncol(X)))
  expect_identical(rownames(fs$scores), rownames(fs$influence))
  ## 2SLS FOC: scores sum to ~0 across clusters
  expect_lt(max(abs(colSums(fs$scores))), 1e-7 * max(abs(fs$scores)))
  ## sandwich identity: V = c * crossprod(A^{-1} s_g rows)
  expect_equal(unname(fs$vcov),
               unname(fs$adjustment * crossprod(fs$influence)),
               tolerance = 1e-10)
  ## default call returns no scores
  fs0 <- cluster_vcov_2sls(X, Z, y, beta, cl)
  expect_null(fs0$scores)
  expect_equal(fs0$vcov, fs$vcov)
})

test_that("triangular assembly equals the brute-force joint sandwich", {
  set.seed(123)
  G <- 30L; K1 <- 4L; K2 <- 3L
  gnames <- paste0("g", seq_len(G))
  s1 <- matrix(rnorm(G * K1), G, dimnames = list(gnames, paste0("b", 1:K1)))
  s2 <- matrix(rnorm(G * K2), G, dimnames = list(gnames, paste0("w", 1:K2)))
  A <- crossprod(matrix(rnorm(20 * K1), 20)) + diag(K1)
  J_2w <- matrix(rnorm(K2 * K2), K2) + 3 * diag(K2)   # well-conditioned, NOT symmetric
  J_2b <- matrix(rnorm(K2 * K1), K2)
  adjustment <- 1.37

  psi_b <- t(solve(A, t(s1)))
  dimnames(psi_b) <- list(gnames, paste0("b", 1:K1))
  mt <- assemble_triangular_mt_vcov(psi_b, s2, J_2w, J_2b,
                                    adjustment = adjustment)

  ## brute force: theta_hat - theta = -J^{-1} sum_g s_g per cluster
  J <- rbind(
    cbind(-A, matrix(0, K1, K2)),
    cbind(J_2b, J_2w)
  )
  S <- crossprod(cbind(s1, s2))
  Jinv <- solve(J)
  V_ref <- adjustment * Jinv %*% S %*% t(Jinv)

  expect_equal(unname(mt$vcov), unname(V_ref), tolerance = 1e-10)
  expect_equal(unname(mt$se), unname(sqrt(diag(V_ref))), tolerance = 1e-10)
  expect_identical(colnames(mt$vcov),
                   c(paste0("b", 1:K1), paste0("w", 1:K2)))
  ## beta block is untouched by the wage stage (triangularity)
  expect_equal(unname(mt$vcov[1:K1, 1:K1]),
               unname(adjustment * crossprod(psi_b)), tolerance = 1e-10)
})

test_that("wage-block score transform with slack penalty (D = 0) leaves the sandwich unchanged", {
  ## 07's penalized wage FOC reduces, when the penalty is slack, to
  ## transforming the wage equations by the fixed nonsingular J_2w':
  ## scores -> s2 %*% J_2w, J_2w -> J_2w' J_2w, J_2b -> J_2w' J_2b.
  set.seed(31)
  G <- 25L; K1 <- 3L; K2 <- 4L
  gnames <- paste0("g", seq_len(G))
  s1 <- matrix(rnorm(G * K1), G, dimnames = list(gnames, paste0("b", 1:K1)))
  s2 <- matrix(rnorm(G * K2), G, dimnames = list(gnames, paste0("w", 1:K2)))
  A <- crossprod(matrix(rnorm(15 * K1), 15)) + diag(K1)
  J_2w <- matrix(rnorm(K2 * K2), K2) + 3 * diag(K2)
  J_2b <- matrix(rnorm(K2 * K1), K2)
  psi_b <- t(solve(A, t(s1)))
  dimnames(psi_b) <- list(gnames, paste0("b", 1:K1))

  v0 <- assemble_triangular_mt_vcov(psi_b, s2, J_2w, J_2b)
  s2h <- s2 %*% J_2w; colnames(s2h) <- colnames(s2)
  v1 <- assemble_triangular_mt_vcov(psi_b, s2h,
                                    t(J_2w) %*% J_2w, t(J_2w) %*% J_2b)
  expect_equal(unname(v1$vcov), unname(v0$vcov), tolerance = 1e-9)
})

test_that("assembly validates cluster alignment and dimensions", {
  G <- 5L
  gn <- paste0("g", 1:G)
  psi_b <- matrix(0, G, 2, dimnames = list(gn, NULL))
  s2 <- matrix(0, G, 2, dimnames = list(rev(gn), NULL))
  expect_error(
    assemble_triangular_mt_vcov(psi_b, s2, diag(2), matrix(0, 2, 2)),
    "identical"
  )
})

test_that("the estimator returns demand and wage-premium parameters only", {
  ## There is no price step: the parameter table is the demand block followed
  ## by the wage premiums, and nothing about a base wage level.
  args <- names(formals(estimate_structural_parameters))
  expect_false("min_wage_levels" %in% args)
  expect_false(exists("fit_price_parameters"))
  expect_false(exists("add_price_adjustment"))
})
