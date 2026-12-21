#' =============================================================================
#' STEP 23a: Parameter Draws for Counterfactual Uncertainty
#' =============================================================================
#' Draws parameter vectors theta_r ~ N(theta_hat, V), where theta_hat is the
#' reported point estimate (06_parameters.rds) and V is the reported
#' Murphy-Topel variance-covariance matrix (07_murphy_topel_vcov.rds$vcov).
#' Each draw is pushed through 09 -> 12 -> 13 -> 14-17 -> 18 by
#' 23b_run_draw.R, and 23c_summarize_draws.R turns the results into tables.
#'
#' The full 123-vector is drawn. Only rho (3), the skills (75) and the wage
#' premiums (12) enter the counterfactuals; the 33 county x quarter demand
#' intercepts are zeroed out in 13_counterfactual_prep.R, so drawing them is
#' harmless, and the 90 relevant coordinates have exactly their marginal
#' N(theta_hat_90, V_90).
#'
#' V is rank-deficient (clustered by salon; Cook has 13 clusters), so draws use
#' the eigendecomposition V = Q L Q' (tiny negative eigenvalues clipped to 0):
#'   theta_r = theta_hat + Q L^(1/2) z_r,  z_r ~ N(0, I).
#'
#' Draws with rho >= 0 in any county (upward-sloping or flat demand) are
#' rejected and replaced; the rejection rate is recorded.
#'
#' Inputs:
#'   - results/data/06_parameters.rds
#'   - results/data/07_murphy_topel_vcov.rds
#' Output:
#'   - results/data/23_parameter_draws.rds
#'
#' Env: JMP_N_PARAM_DRAWS (default 1000), JMP_PARAM_DRAW_SEED (default 20261118)
#' =============================================================================

library("data.table")
source("config.R")

n_draws <- as.integer(Sys.getenv("JMP_N_PARAM_DRAWS", unset = "1000"))
seed <- as.integer(Sys.getenv("JMP_PARAM_DRAW_SEED", unset = "20261118"))
stopifnot(is.finite(n_draws), n_draws > 0L, is.finite(seed))

params_path <- file.path("results", "data", "06_parameters.rds")
vcov_path <- file.path("results", "data", "07_murphy_topel_vcov.rds")
out_path <- file.path("results", "data", "23_parameter_draws.rds")
assert_required_files(c(params_path, vcov_path))

params <- as.data.table(readRDS(params_path))
mt <- readRDS(vcov_path)
V <- mt$vcov
parm_names <- params$parm_name
theta_hat <- setNames(params$coefficients, parm_names)

## 07 assembles V positionally in parameter-table order (demand block, then
## wage premiums); the demand intercepts reuse names across counties, so the
## check is positional.
stopifnot(nrow(V) == length(theta_hat), ncol(V) == length(theta_hat),
          identical(names(mt$se), parm_names), all(is.finite(V)))

rho_idx <- grep(":cust_price$", parm_names)
skill_idx <- grep(":avg_labor:B_raw", parm_names)
wage_idx <- grep(":avg_labor:E_raw", parm_names)
fe_idx <- setdiff(seq_along(parm_names), c(rho_idx, skill_idx, wage_idx))
stopifnot(length(rho_idx) == length(CONFIG$counties), all(theta_hat[rho_idx] < 0))
message("Parameters: ", length(rho_idx), " rho, ", length(skill_idx), " skills, ",
        length(wage_idx), " wage premiums, ", length(fe_idx),
        " demand intercepts (not used by the counterfactuals).")

## Eigen square root of V.
V_sym <- (V + t(V)) / 2
eig <- eigen(V_sym, symmetric = TRUE)
n_negative <- sum(eig$values < 0)
min_eigen <- min(eig$values)
lambda <- pmax(eig$values, 0)
## Clipping is only for round-off; a materially negative eigenvalue means V is
## not a valid covariance matrix and the draws would be wrong.
stopifnot(min_eigen > -1e-8 * max(eig$values))
root <- eig$vectors %*% diag(sqrt(lambda))
message("V: ", n_negative, " negative eigenvalue(s) clipped (min ", signif(min_eigen, 3),
        "); numerical rank ", sum(lambda > 1e-12 * max(lambda)), " of ", length(lambda), ".")

## Per-county rank of the relevant (rho, skills, premiums) block, on the
## correlation scale (raw-scale eigenvalues mix units).
relevant_idx <- c(rho_idx, skill_idx, wage_idx)
county_rank <- sapply(CONFIG$counties, function(cnty) {
  ii <- relevant_idx[grepl(paste0("county\\)", cnty, ":"), parm_names[relevant_idx])]
  S <- V_sym[ii, ii]
  d <- sqrt(diag(S))
  ev <- eigen(S / outer(d, d), symmetric = TRUE, only.values = TRUE)$values
  c(n_params = length(ii), rank = sum(ev > 1e-10))
})
print(county_rank)

## Draw candidates in batches until n_draws are accepted.
set.seed(seed)
accepted <- matrix(NA_real_, 0L, length(theta_hat))
n_candidates <- 0L
rejected_by_county <- setNames(integer(length(rho_idx)), parm_names[rho_idx])
n_rejected <- 0L
batch <- max(100L, ceiling(1.2 * n_draws))
## Candidates are consumed in order; the rejection counts cover exactly the
## candidates examined up to the n_draws-th acceptance.
while (nrow(accepted) < n_draws) {
  Z <- matrix(rnorm(batch * length(theta_hat)), batch)
  cand <- sweep(Z %*% t(root), 2, theta_hat, "+")
  bad_rho <- cand[, rho_idx, drop = FALSE] >= 0
  reject <- rowSums(bad_rho) > 0
  need <- n_draws - nrow(accepted)
  used <- if (sum(!reject) >= need) seq_len(which(cumsum(!reject) == need)[1]) else seq_len(batch)
  n_candidates <- n_candidates + length(used)
  n_rejected <- n_rejected + sum(reject[used])
  rejected_by_county <- rejected_by_county + colSums(bad_rho[used, , drop = FALSE])
  accepted <- rbind(accepted, cand[used[!reject[used]], , drop = FALSE])
}
colnames(accepted) <- parm_names
stopifnot(nrow(accepted) == n_draws, n_candidates == n_draws + n_rejected,
          all(accepted[, rho_idx] < 0))
rejection_rate <- n_rejected / n_candidates
message("Candidates drawn: ", n_candidates, "; rejected (some rho >= 0): ", n_rejected,
        " (", round(100 * rejection_rate, 2), "%). By county: ",
        paste(names(rejected_by_county), rejected_by_county, collapse = "; "))

## Moment checks on the accepted draws (rejection truncates the rho margins, so
## the rho means shift slightly toward more negative values by construction).
draw_mean_dev <- (colMeans(accepted) - theta_hat) / sqrt(pmax(diag(V_sym), 1e-300))
cov_dev <- max(abs(cov(accepted) - V_sym)) / max(abs(V_sym))
message("Accepted draws: max |mean - theta_hat| / se = ",
        signif(max(abs(draw_mean_dev[diag(V_sym) > 0])), 3),
        "; max |cov - V| / max|V| = ", signif(cov_dev, 3))

## Pilot set for the pre-run checks: draws 1-9 plus the accepted draw with the
## smallest |rho| in any county (the hardest case for the solvers).
min_abs_rho <- apply(abs(accepted[, rho_idx, drop = FALSE]), 1, min)
extreme_id <- which.min(min_abs_rho)
pilot_ids <- sort(unique(c(1:min(9L, n_draws), extreme_id)))
message("Smallest |rho| among accepted draws: draw ", extreme_id, " (",
        signif(min_abs_rho[extreme_id], 3), "). Pilot ids: ",
        paste(pilot_ids, collapse = ", "))

ensure_directory(dirname(out_path))
saveRDS(list(
  theta_hat = theta_hat,
  draws = accepted,
  index = list(rho = rho_idx, skill = skill_idx, wage = wage_idx, fe = fe_idx),
  n_draws = n_draws,
  n_candidates = n_candidates,
  n_rejected = n_rejected,
  rejection_rate = rejection_rate,
  rejected_by_county = rejected_by_county,
  seed = seed,
  eigen = list(n_negative_clipped = n_negative, min_eigen = min_eigen,
               rank = sum(lambda > 1e-12 * max(lambda))),
  county_rank = county_rank,
  moment_check = list(max_mean_dev_se = max(abs(draw_mean_dev[diag(V_sym) > 0])),
                      max_cov_rel_dev = cov_dev),
  pilot_ids = pilot_ids,
  extreme_rho_id = extreme_id,
  sources = list(params = params_path, vcov = vcov_path,
                 params_md5 = unname(tools::md5sum(params_path)),
                 vcov_md5 = unname(tools::md5sum(vcov_path))),
  created_at = Sys.time()
), out_path)
message("Wrote ", out_path)
