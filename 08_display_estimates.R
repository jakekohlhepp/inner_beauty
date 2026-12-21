#' =============================================================================
#' STEP 08: Display Point Estimates and Moment Fit
#' =============================================================================
#' Renders the three estimation-result tables (price sensitivity, wage
#' premiums/skills, demand time effects) and the moment-fit summary for the
#' two estimated blocks (demand, labor demand). By default all parameter
#' standard errors use the same joint Murphy-Topel covariance as step 23a.
#'
#' Inputs:
#'   - mkdata/data/01_keytask.rds
#'   - results/data/06_parameters.rds
#'   - results/data/07_murphy_topel_vcov.rds (default, all parameters)
#'   - results/data/07_first_stage_vcov.rds and results/data/07_bootstrap.rds
#'     (legacy JMP_STRUCTURAL_SE_SOURCE=draws only)
#'   - mkdata/data/04_estimation_sample.rds
#'   - preamble.R
#'
#' Outputs:
#'   - results/out/tables/08_org_price.tex
#'   - results/out/tables/08_wages_skills_<county>.tex (one per county)
#'   - results/out/tables/08_time_effects.tex
#'   - results/out/tables/08_model_fit.tex
#' =============================================================================

library('data.table')
library('lubridate')
library('stringr')
library('knitr')
library('kableExtra')
library('gmm')

source('config.R')

ensure_directory('results/out/tables')

spec_log <- function(x) ifelse(x == 0 | is.nan(x), 0, log(x))

keytask_path <- file.path(CONFIG$prep_output_dir, "01_keytask.rds")
parameters_path <- file.path("results", "data", "06_parameters.rds")
assert_required_files(c(keytask_path, parameters_path))

key_task <- data.table(readRDS(keytask_path))
key_task[clust == 5, rep_text_cluster := "Nail/Misc."]
key_task[clust == 3, rep_text_cluster := "Blowdry/Style/Etc."]
all_results <- readRDS(parameters_path)
point_estimates <- all_results$coefficients
names(point_estimates) <- all_results$parm_name
point_estimates_demand_flag <- all_results$demand
all_results[, county := str_extract(parm_name, "(?i)(?<=factor\\(county\\))[0-9]*")]
all_results[, quarter_year := str_extract(parm_name, "(?i)(?<=factor\\(quarter_year\\))\\d+\\.*\\d*")]


all_results[, other_part := paste0("factor\\(county\\)", county, "\\:")]
all_results[!is.na(quarter_year), other_part := paste0(other_part, "factor\\(quarter_year\\)", quarter_year)]
all_results[, other_part := str_replace(parm_name, other_part, "")]
all_results[str_detect(parm_name, "task_mix"), task := as.numeric(str_extract(parm_name, "(?i)(?<=task_mix_)[0-9]"))]
all_results[str_detect(parm_name, "B_raw_[0-9]_[0-9]"), task := as.numeric(str_extract(parm_name, "(?i)(?<=B_raw_)[0-9]"))]
all_results[str_detect(parm_name, "E_raw_"), worker_type := as.numeric(str_extract(parm_name, "(?i)(?<=E_raw_)[0-9]"))]
all_results[str_detect(parm_name, "B_raw_[0-9]_[0-9]"), worker_type := as.numeric(str_sub(parm_name, start = -1,))]
all_results <- merge(all_results, key_task[, c("task", "rep_text_cluster")], by = "task", all.x = TRUE)
all_results[, county_name := ifelse(county == "17031", "Cook", ifelse(county == "36061", "New York", "Los Angeles"))]


## The legacy draws option uses standalone 2SLS SEs for demand when available.
legacy_draws <- identical(CONFIG$structural_se_source, "draws")
bootstrap_path <- file.path("results", "data", "07_bootstrap.rds")
first_stage_path <- file.path("results", "data", "07_first_stage_vcov.rds")

all_se <- NULL
if (legacy_draws && file.exists(bootstrap_path)) {
  all_bootreps <- data.table(readRDS(bootstrap_path))
  parameter_cols <- names(point_estimates)

  if (identical(ncol(all_bootreps), length(parameter_cols) + 1L) &&
      identical(names(all_bootreps)[1], "iteration")) {
    setnames(all_bootreps, old = names(all_bootreps)[-1], new = parameter_cols)
  }

  missing_parameter_cols <- setdiff(parameter_cols, names(all_bootreps))
  if (length(missing_parameter_cols) > 0L) {
    stop("Bootstrap file is missing coefficient columns: ",
         paste(missing_parameter_cols, collapse = ", "))
  }

  ## Default (CONFIG$bootstrap_se_filter_to_ok = FALSE): compute SEs over ALL
  ## non-error reps and FLAG the soft-reverted / non-converged ones via message,
  ## rather than dropping them or erroring out. status=="error" reps have no
  ## parameter columns and are always excluded. Set
  ## JMP_BOOTSTRAP_SE_FILTER_TO_OK=true to restore the strict ok-only filter.
  if ("status" %in% names(all_bootreps)) {
    error_reps <- all_bootreps[!is.na(status) & status == "error"]
    if (nrow(error_reps) > 0L) {
      message("08: dropping ", nrow(error_reps),
              " status=error replication(s) (no parameters): ",
              paste(head(error_reps$iteration, 10L), collapse = ", "),
              if (nrow(error_reps) > 10L) ", ..." else "")
      all_bootreps <- all_bootreps[is.na(status) | status != "error"]
    }
    flagged <- all_bootreps[!is.na(status) & status != "ok"]
    if (nrow(flagged) > 0L) {
      flag_summary <- flagged[, .N, by = status][order(-N)]
      flag_text <- paste(sprintf("%s=%d", flag_summary$status, flag_summary$N), collapse = ", ")
      if (isTRUE(CONFIG$bootstrap_se_filter_to_ok)) {
        message("08: FILTERING OUT ", nrow(flagged),
                " non-ok replication(s) before SE (JMP_BOOTSTRAP_SE_FILTER_TO_OK=true): ", flag_text)
        all_bootreps <- all_bootreps[status == "ok"]
      } else {
        message("08: KEEPING ", nrow(flagged),
                " flagged (soft-reverted / non-converged) replication(s) in the SE distribution: ",
                flag_text, ". Set JMP_BOOTSTRAP_SE_FILTER_TO_OK=true to exclude them.")
      }
    }
  }

  for (conv_col in intersect(c("wage_convergence", "price_convergence"), names(all_bootreps))) {
    bad_conv <- all_bootreps[!is.na(get(conv_col)) & get(conv_col) != 0L]
    if (nrow(bad_conv) > 0L) {
      message("08: ", nrow(bad_conv), " replication(s) with ", conv_col,
              " != 0 retained in SE distribution: ",
              paste(head(paste0("iteration ", bad_conv$iteration, " (code=", bad_conv[[conv_col]], ")"), 10L),
                    collapse = ", "),
              if (nrow(bad_conv) > 10L) ", ..." else "")
    }
  }

  if (nrow(all_bootreps) < 2L) {
    stop("At least two successful bootstrap replications are required to compute standard errors.")
  }

  all_se <- all_bootreps[, lapply(.SD, stats::sd), .SDcols = parameter_cols]
  all_se <- melt(all_se, measure.vars = parameter_cols,
                 variable.name = "parm_name", value.name = "se",
                 variable.factor = FALSE)
  all_se <- merge(
    data.table(parm_name = parameter_cols, demand = point_estimates_demand_flag),
    all_se,
    by = "parm_name",
    sort = FALSE
  )
}

if (identical(CONFIG$structural_se_source, "murphy_topel")) {
  mt_path <- file.path("results", "data", "07_murphy_topel_vcov.rds")
  if (!file.exists(mt_path)) {
    stop("Missing ", mt_path, ". Run 07_vcov.R first.")
  }
  mt <- readRDS(mt_path)
  ## Step 07 saves the joint SE vector in step 06 parameter order. Check
  ## alignment before joining to the display rows, which have been reordered.
  if (!identical(names(mt$se), names(point_estimates)) ||
      anyDuplicated(names(mt$se)) || any(!is.finite(mt$se))) {
    stop("Joint Murphy-Topel SEs must be finite and match the parameters in ",
         parameters_path, ". Re-run 07_vcov.R.")
  }
  all_se <- data.table(parm_name = names(point_estimates),
                       demand = point_estimates_demand_flag,
                       se = unname(mt$se))
  message("08: all parameter SEs = joint Murphy-Topel sandwich (G = ",
          mt$n_clusters, " clusters, k_total = ", mt$k_total, ").")
} else if (!legacy_draws) {
  stop("JMP_STRUCTURAL_SE_SOURCE must be murphy_topel or draws.")
} else if (file.exists(first_stage_path)) {
  first_stage <- readRDS(first_stage_path)
  if (is.null(all_se)) {
    all_se <- data.table(parm_name = names(point_estimates),
                         demand = point_estimates_demand_flag,
                         se = NA_real_)
  }
  fs_se <- data.table(parm_name = names(first_stage$se),
                      analytic_se = as.numeric(first_stage$se))
  all_se <- merge(all_se, fs_se, by = "parm_name", all.x = TRUE, sort = FALSE)
  missing_analytic <- all_se[demand == TRUE & is.na(analytic_se), parm_name]
  if (length(missing_analytic) > 0L) {
    stop("07_first_stage_vcov.rds is missing analytical SEs for demand parameters: ",
         paste(head(missing_analytic, 10L), collapse = ", "))
  }
  all_se[demand == TRUE, se := analytic_se]
  all_se[, analytic_se := NULL]
  message("08: demand SEs = analytical clustered 2SLS (cluster = ",
          first_stage$cluster_variable, ", G = ", first_stage$n_clusters,
          "); structural SEs from source '", CONFIG$structural_se_source,
          "' (see the structural-SE message below).")
} else if (!is.null(all_se)) {
  message("08: results/data/07_first_stage_vcov.rds not found; demand SEs fall ",
          "back to the across-rep SD. Re-run 07_vcov.R to generate the ",
          "analytical first-stage SEs.")
}

if (!is.null(all_se)) {
  all_results <- merge(all_results, all_se, by = c("parm_name", "demand"))
  stopifnot(nrow(all_results) == nrow(all_se))
  ## Parameters without an SE print "-" rather than a fabricated number.
  all_results[, se_formatted := "-"]
  all_results[!is.na(se),
              se_formatted := str_replace(as.character(paste0("(", format(round(se, 3), nsmall = 3), ")")), " 0.", ".")]
  all_results[, se := NULL]
  setnames(all_results, "se_formatted", "se")
} else {
  all_results[, se := "-", ]
}
## blanks are county-quarter fixed effects in the quality (demand) equation.

## format point estimates and se
# flip sign of rho for display
all_results[other_part == "cust_price", coefficients := -coefficients]
all_results[, coefficients := as.character(format(round(coefficients, 3), nsmall = 3)), ]

## melt so se is lower
all_results <- melt(all_results, id.vars = c("parm_name", "other_part", "county_name", "rep_text_cluster", "quarter_year", "worker_type", "demand"), measure.vars = c("se", "coefficients"))
all_results[, variable := as.character(variable)]
setkey(all_results, "county_name", "quarter_year", "other_part", "variable", "rep_text_cluster")
setnames(all_results, "county_name", "County")
## nice names
all_results[other_part == "cust_price", nice_name := "Price Sensitivity"]
all_results[other_part == "org_cost", nice_name := "Reference Org. Cost"]
all_results[other_part == "" & demand == TRUE, nice_name := "Demand Level"]

## order by county, quarter year,task, coefficient than se

### table 1: org costs and price sensitivity for all markets
output <- all_results[other_part %in% c("cust_price", "org_cost"), c("County", "nice_name", "variable", "value")]
output <- dcast(output, County + variable ~ nice_name)
output[which(!as.logical(1:nrow(output) %% 2)), County := ""]
kable(output[, -"variable"], "latex", align = "c", booktabs = TRUE, linesep = c(""), escape = F, caption = NA, label = NA) %>%
  cat(., file = "results/out/tables/08_org_price.tex")


### table 2: wages and skills (one table per market)


for (cnty in unique(all_results$County)) {
  print(cnty)
  if (is.na(cnty)) next
  output <- all_results[County == cnty & !is.na(worker_type), c("worker_type", "value", "rep_text_cluster", "variable")]
  output[, rep_text_cluster := ifelse(is.na(rep_text_cluster), "Wage", rep_text_cluster)]
  output <- dcast(output, worker_type + variable ~ rep_text_cluster, value.var = "value")
  output[is.na(Wage) & variable == "coefficients", Wage := "-"]
  output[is.na(Wage) & variable == "se", Wage := "-"]
  setcolorder(output, c("worker_type", "variable", "Wage"))
  setnames(output, "worker_type", "Worker Skill Set")
  print(output[, -"variable"])
  kable(output[, -"variable"], "latex", align = "c", booktabs = TRUE, linesep = c(""), escape = F, caption = NA, label = NA) %>%
    cat(., file = paste0("results/out/tables/08_wages_skills_", gsub(" ", "", cnty), ".tex"))


}

### table 3: demand time fixed effects (the pricing equation is not estimated,
### so there are no wage-level, cost-level or material-cost parameters)
output <- all_results[nice_name %in% "Demand Level", c("nice_name", "County", "quarter_year", "value", "variable")]
output[, quarter_year := gsub("\\.", "Q", quarter_year)]
output <- dcast(output, County + nice_name + variable ~ quarter_year, value.var = "value")
## The first estimation quarter is the reference period of the demand fixed
## effects, so it has no parameter: show it as "-" to keep one column per
## quarter.
quarter_labels <- gsub("\\.", "Q", as.character(sort(CONFIG$estimation_quarters)))
for (q_lab in setdiff(quarter_labels, names(output))) {
  output[, (q_lab) := NA_character_]
}
quarter_cols <- intersect(quarter_labels, names(output))
for (q_lab in quarter_cols) {
  set(output, which(is.na(output[[q_lab]])), q_lab, "-")
}
setcolorder(output, c("County", "nice_name", "variable", quarter_cols))
setnames(output, "nice_name", "Parameter")
kable(output[, -"variable"], "latex", align = "c", booktabs = TRUE, linesep = c(""), escape = F, caption = NA, label = NA) %>%
  cat(., file = "results/out/tables/08_time_effects.tex")




#### display targeted moments and the model output.
rm(list = setdiff(ls(all.names = TRUE), c("point_estimates", "CONFIG")))
source('config.R')  # re-load helper functions wiped by the rm() above
spec_log <- function(x) ifelse(x == 0 | is.nan(x), 0, log(x))

estimation_sample_path <- file.path(CONFIG$prep_output_dir, "04_estimation_sample.rds")
assert_required_files(estimation_sample_path)

estimation_sample <- readRDS(estimation_sample_path)
working_data <- data.table(estimation_sample$working_data)
estim_matrix <- estimation_sample$estim_matrix

source('preamble.R')
estimation_objects <- build_estimation_setup(working_data, estim_matrix, config = CONFIG)
beta <- estimation_objects$beta
mm_1 <- estimation_objects$mm_1
z_mm_1 <- estimation_objects$z_mm_1

## Wage block sits immediately after the demand block; its width is
## (n_worker_types - 1) x n_counties rather than a hardcoded 12.
n_wage_coefs <- (CONFIG$n_worker_types - 1L) * length(CONFIG$counties)
wage_pos <- nrow(beta) + seq_len(n_wage_coefs)
beta_2_subset <- point_estimates[wage_pos]
stopifnot(all(grepl(":avg_labor:E_raw_[0-9]+$", names(beta_2_subset))))
stopifnot(length(point_estimates) == nrow(beta) + n_wage_coefs)


if (get_os() == "windows") {
  clust <- make_windows_solver_cluster(CONFIG)
  on.exit(stopCluster(clust), add = TRUE)
} else {
  clust <- NULL
}

##### initialize

moments_part1 <- data.table(moment_name = colnames(z_mm_1), model_interact = "Log Market Share",
                            raw_moments = colMeans(matrix(estim_matrix$log_rel_mkt, nrow = nrow(z_mm_1), ncol = ncol(z_mm_1), byrow = FALSE) * z_mm_1),
                            model_moments = colMeans(matrix(mm_1 %*% beta, nrow = nrow(z_mm_1), ncol = ncol(z_mm_1), byrow = FALSE) * z_mm_1))


moments_part2 <- eval_moments(theta = beta_2_subset, x = estim_matrix,
                              beta = beta, beta_2_subset = beta_2_subset,
                              config = CONFIG, clust = clust)
moments_part2 <- cbind(data.table(moments_part2), rownames(moments_part2))
colnames(moments_part2) <- c("model_moments", "raw_moments", "moment_name")
moments_part2[, model_interact := "Labor Demand"]


moment_mat <- rbind(moments_part1, moments_part2)

moment_mat[, county := str_extract(moment_name, "(?i)(?<=factor\\(county\\))[0-9]*")]
moment_mat[, county_name := ifelse(county == "17031", "Chicago", ifelse(county == "36061", "Manhattan", "Los Angeles"))]
moment_mat[, quarter_year := str_extract(moment_name, "(?i)(?<=factor\\(quarter_year\\))\\d+\\.*\\d*")]

moment_mat[, other_part := ""]
moment_mat[!is.na(county), other_part := paste0("factor\\(county\\)", county, "\\:")]
moment_mat[!is.na(quarter_year), other_part := paste0(other_part, "factor\\(quarter_year\\)", quarter_year)]
moment_mat[, other_part := str_replace(moment_name, other_part, "")]
moment_mat[is.na(other_part), other_part := ""]


# drop worker-type-1 labor-demand moments (collinear reference type). Those moments
# are named "county<fips>:E_1" (build_worker_moment_matrix), and by this point
# other_part has been stripped to "" for the whole Labor Demand block -- so filter on
# moment_name, matching the real ":E_1" name (the old "E_raw_1" grep never matched, so
# all 5 worker types leaked into the model-fit table instead of the intended 4).
moment_mat <- moment_mat[!(model_interact == "Labor Demand" & str_detect(moment_name, ":E_1$"))]

moment_mat[, other_part := str_replace(other_part, "E_raw_[0-9]", "E_raw")]
moment_mat[, other_part := str_replace(other_part, "B_raw_[0-9]_[0-9]", "B_raw")]
moment_mat[, other_part := str_replace(other_part, "task_mix_[0-9]", "task_mix")]

summary_moments <- moment_mat[, .(count = .N, mean_model = mean(model_moments), mean_data = mean(raw_moments),
                                   r2 = 1 - sum((raw_moments - model_moments)^2) / sum((raw_moments - mean(raw_moments))^2)),
                              by = c("model_interact", "other_part")]

summary_moments[model_interact == "Labor Demand", other_part := "County-Skill Set"]
summary_moments[model_interact == "Log Market Share" & other_part == "", other_part := "County-Quarter"]
summary_moments[model_interact == "Log Market Share" & other_part == "dye_instrument", other_part := "County-Dye Instrument"]
summary_moments[model_interact == "Log Market Share" & other_part == "avg_labor:B_raw", other_part := "County-Task Assignments"]
stopifnot(nrow(summary_moments[is.na(other_part) | other_part == "", ]) == 0)

summary_moments[, mean_model := as.character(format(round(mean_model, 2), nsmall = 2)), ]
summary_moments[, mean_data := as.character(format(round(mean_data, 2), nsmall = 2)), ]
summary_moments[, r2 := as.character(format(round(r2, 3), nsmall = 3)), ]
setnames(summary_moments, old = c("model_interact", "other_part", "count", "mean_model", "mean_data", "r2"),
         new = c("Equation", "Instrument", "Count", "Avg. Model", "Avg. Data", "R2"))
kable(summary_moments, "latex", align = "c", booktabs = TRUE, linesep = c(""), escape = F, caption = NA, label = NA) %>%
  cat(., file = "results/out/tables/08_model_fit.tex")
