if (!exists("CONFIG")) {
  source("config.R")
}

if (!exists("pso_solve") || !exists("solver_value")) {
  source(project_path("utils", "structural_solver.R"))
}

load_counterfactual_packages <- function(extra_packages = NULL) {
  required_packages <- unique(c(
    "data.table",
    "lubridate",
    "rootSolve",
    "stringr",
    "lamW",
    "pracma",
    "BB",
    "SQUAREM",
    "nleqslv",
    extra_packages
  ))

  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]

  if (length(missing_packages) > 0) {
    stop(
      "Missing required package(s): ",
      paste(missing_packages, collapse = ", "),
      "\nInstall them before running the counterfactual pipeline."
    )
  }

  invisible(lapply(required_packages, function(pkg) {
    suppressPackageStartupMessages(
      library(pkg, character.only = TRUE)
    )
  }))
}

counterfactual_data_path <- function(filename, config = CONFIG) {
  project_path(config$counterfactual_data_dir, filename)
}

legacy_counterfactual_data_path <- function(filename, config = CONFIG) {
  project_path(config$legacy_counterfactual_data_dir, filename)
}

counterfactual_output_path <- function(filename, type = c("tables", "figures"),
                                       config = CONFIG) {
  type <- match.arg(type)
  base_dir <- if (type == "tables") {
    config$counterfactual_table_dir
  } else {
    config$counterfactual_figure_dir
  }

  project_path(base_dir, filename)
}

legacy_counterfactual_output_path <- function(filename,
                                              type = c("tables", "figures"),
                                              config = CONFIG) {
  type <- match.arg(type)
  base_dir <- if (type == "tables") {
    config$legacy_counterfactual_table_dir
  } else {
    config$legacy_counterfactual_figure_dir
  }

  project_path(base_dir, filename)
}

ensure_counterfactual_dirs <- function(config = CONFIG) {
  dirs <- c(
    project_path(config$counterfactual_data_dir),
    project_path(config$counterfactual_table_dir),
    project_path(config$counterfactual_figure_dir)
  )

  invisible(lapply(dirs, ensure_directory))
}

first_existing_path <- function(paths, description = "path") {
  clean_paths <- unique(paths[!is.na(paths) & nzchar(paths)])
  matches <- clean_paths[file.exists(clean_paths)]

  if (length(matches) == 0) {
    stop(
      "Missing ", description, ". Checked:\n  ",
      paste(clean_paths, collapse = "\n  ")
    )
  }

  matches[[1]]
}

read_first_existing_rds <- function(paths, description = "RDS input") {
  readRDS(first_existing_path(paths, description))
}

read_counterfactual_parameters <- function(config = CONFIG) {
  read_first_existing_rds(
    c(
      project_path("results", "data", "06_parameters.rds"),
      legacy_counterfactual_data_path("02_00_parameters.rds", config)
    ),
    description = "counterfactual parameter file"
  )
}

read_counterfactual_rds <- function(filename, legacy_filenames = filename,
                                    description = filename, config = CONFIG) {
  read_first_existing_rds(
    c(
      counterfactual_data_path(filename, config),
      legacy_counterfactual_data_path(legacy_filenames, config)
    ),
    description = description
  )
}

save_counterfactual_rds <- function(object, filename, legacy_filename = NULL,
                                    config = CONFIG) {
  ensure_counterfactual_dirs(config)

  standard_path <- counterfactual_data_path(filename, config)
  ensure_directory(dirname(standard_path))
  saveRDS(object, standard_path)

  if (!is.null(legacy_filename)) {
    legacy_path <- legacy_counterfactual_data_path(legacy_filename, config)
    ensure_directory(dirname(legacy_path))
    saveRDS(object, legacy_path)
  }

  invisible(standard_path)
}

write_counterfactual_text <- function(text, filename, type = c("tables", "figures"),
                                      legacy_filename = NULL, config = CONFIG) {
  type <- match.arg(type)
  ensure_counterfactual_dirs(config)

  output_path <- counterfactual_output_path(filename, type, config)
  ensure_directory(dirname(output_path))
  cat(text, file = output_path)

  if (!is.null(legacy_filename)) {
    legacy_path <- legacy_counterfactual_output_path(legacy_filename, type, config)
    ensure_directory(dirname(legacy_path))
    cat(text, file = legacy_path)
  }

  invisible(output_path)
}

save_counterfactual_plot <- function(filename, legacy_filename = NULL,
                                     config = CONFIG, ...) {
  ensure_counterfactual_dirs(config)

  output_path <- counterfactual_output_path(filename, "figures", config)
  ensure_directory(dirname(output_path))
  ggplot2::ggsave(output_path, ...)

  if (!is.null(legacy_filename)) {
    legacy_path <- legacy_counterfactual_output_path(
      legacy_filename,
      "figures",
      config
    )
    ensure_directory(dirname(legacy_path))
    ggplot2::ggsave(legacy_path, ...)
  }

  invisible(output_path)
}

get_counterfactual_market_parms <- function(all_results) {
  market_parms <- all_results$coefficients
  names(market_parms) <- all_results$parm_name
  market_parms
}

#' Names of the per-firm worker-share columns: E_1, E_2, ..., E_n.
counterfactual_e_field_names <- function(config = CONFIG) {
  paste0("E_", seq_len(config$n_worker_types))
}

#' Names of the per-firm B (assignment) fields, in column-major order over
#' the (n_worker_types x n_task_types) matrix. The downstream pattern
#' "B_<task>_<worker>" matches a flattened B[worker, task] keeping
#' as.vector(B) aligned with these names.
counterfactual_b_field_names <- function(config = CONFIG) {
  as.vector(vapply(
    seq_len(config$n_task_types),
    function(task_id) paste0("B_", task_id, "_", seq_len(config$n_worker_types)),
    character(config$n_worker_types)
  ))
}

#' Names of the per-market total-labor columns: tot_1, tot_2, ..., tot_n.
counterfactual_tot_labor_field_names <- function(config = CONFIG) {
  paste0("tot_", seq_len(config$n_worker_types))
}

compute_counterfactual_total_labor <- function(working_data, config = CONFIG) {
  ## Target uses the hybrid E_raw_* column (raw observed firm-level employment
  ## when present; filled with model prediction when the firm is outside the
  ## estimation sample). The pure-model E_* columns hold the frictional
  ## fixed-point prediction and have structural zeros for worker types the
  ## skill matrix happens to dominate, which would make the baseline target
  ## itself 0 and the wage solver clear trivially at 0 = 0. The fill at
  ## 13_counterfactual_prep.R:175-179 ensures E_raw_* is complete by the time
  ## this function runs.
  working_data[, {
    totals <- lapply(seq_len(config$n_worker_types), function(idx) {
      sum(weight * salon_share_subdiv * CSPOP * get(paste0("E_raw_", idx)) * avg_labor)
    })
    setNames(totals, paste0("tot_", seq_len(config$n_worker_types)))
  }, by = c("county", "quarter_year")]
}

build_counterfactual_initial_guess <- function(working_data, market_parms,
                                               config = CONFIG) {
  counties <- config$counties
  quarter_years <- as.character(unique(working_data$quarter_year))
  n_markets <- length(counties) * length(quarter_years)
  n_types <- config$n_worker_types

  initial_guess <- vector(mode = "numeric", length = n_markets * n_types)
  lab_wages <- vector(mode = "character", length = n_markets * n_types)
  rho <- setNames(numeric(length(counties)), counties)

  i <- 1
  for (cnty in counties) {
    rho[cnty] <- market_parms[grep(paste0(cnty, ":cust_price$"), names(market_parms))]
    for (qy in quarter_years) {
      idx <- i:(i + n_types - 1)
      ## Wages are measured relative to skill set 1's wage, which is
      ## normalized to zero: the base wage level is not estimated and does not
      ## affect any equilibrium outcome (see counterfactual_wage_coords()).
      initial_guess[idx] <- c(
        0,
        market_parms[grep(paste0(cnty, ":avg_labor:E"), names(market_parms))]
      )
      lab_wages[idx] <- paste0(cnty, "-", qy, "-", seq_len(n_types))
      i <- i + n_types
    }
  }

  names(initial_guess) <- lab_wages

  list(initial_guess = initial_guess, rho = rho)
}

build_counterfactual_tild_theta <- function(working_data, market_parms, rho,
                                            config = CONFIG) {
  tild_theta <- vector(mode = "list", length = length(config$counties))
  names(tild_theta) <- config$counties

  for (cnty in names(tild_theta)) {
    county_quarters <- as.character(unique(working_data[county == cnty]$quarter_year))
    tild_theta[[cnty]] <- vector(mode = "list", length = length(county_quarters))
    names(tild_theta[[cnty]]) <- county_quarters

    for (qy in county_quarters) {
      w_mat <- matrix(
        c(0, market_parms[grep(paste0(cnty, ":avg_labor:E"), names(market_parms))]),
        ncol = config$n_task_types,
        nrow = config$n_worker_types,
        byrow = FALSE
      )

      skills <- matrix(
        market_parms[grep(paste0(cnty, ":avg_labor:B"), names(market_parms))],
        ncol = config$n_task_types,
        nrow = config$n_worker_types,
        byrow = FALSE
      )

      county_theta <- w_mat + (rho[cnty])^(-1) * skills
      tild_theta[[cnty]][[qy]] <- sweep(
        county_theta,
        2,
        apply(county_theta, 2, min),
        FUN = "-"
      )
    }
  }

  tild_theta
}

build_counterfactual_market_context <- function(working_data, all_results,
                                                config = CONFIG) {
  market_parms <- get_counterfactual_market_parms(all_results)
  ## Prefer the saved baseline-equilibrium total labor written by 13_
  ## (model_labor at each market's final wages). If the file isn't there
  ## yet (first-time run before 13_ has been re-executed), fall back to
  ## the data-anchored aggregate. Downstream counterfactuals should target
  ## the baseline equilibrium, not the data anchor, because for markets
  ## where 13_ used the full-5D fallback (Tier 2) the data target is structurally
  ## unreachable.
  saved_total_labor_path <- counterfactual_data_path("13_total_labor.rds", config)
  if (file.exists(saved_total_labor_path)) {
    total_labor <- data.table::as.data.table(readRDS(saved_total_labor_path))
    message("Loaded baseline-equilibrium total_labor from ", saved_total_labor_path)
  } else {
    total_labor <- compute_counterfactual_total_labor(working_data, config)
    message("No 13_total_labor.rds found; using data-anchored ",
            "compute_counterfactual_total_labor() (re-run 13_ to refresh).")
  }
  guess_setup <- build_counterfactual_initial_guess(working_data, market_parms, config)
  tild_theta <- build_counterfactual_tild_theta(
    working_data,
    market_parms,
    guess_setup$rho,
    config
  )

  list(
    market_parms = market_parms,
    total_labor = total_labor,
    total_labor_orig = data.table::copy(total_labor),
    initial_guess = guess_setup$initial_guess,
    rho = guess_setup$rho,
    tild_theta = tild_theta
  )
}

load_counterfactual_context <- function(extra_packages = NULL, config = CONFIG) {
  load_counterfactual_packages(extra_packages)
  ensure_counterfactual_dirs(config)

  working_data <- read_counterfactual_rds(
    "13_working_data.rds",
    legacy_filenames = "13_working_data.rds",
    description = "baseline counterfactual working data",
    config = config
  )
  initial_wages <- read_counterfactual_rds(
    "13_initial_wages.rds",
    legacy_filenames = "13_initial_wages.rds",
    description = "baseline counterfactual wages",
    config = config
  )
  all_results <- read_counterfactual_parameters(config)

  c(
    list(
      working_data = working_data,
      initial_wages = initial_wages,
      all_results = all_results
    ),
    build_counterfactual_market_context(working_data, all_results, config)
  )
}

attach_counterfactual_context <- function(context, env = parent.frame()) {
  warning(
    "attach_counterfactual_context() is deprecated because it hides variable ",
    "provenance. Assign the needed context fields explicitly, e.g. ",
    "working_data <- context$working_data.",
    call. = FALSE
  )
  invisible(context)
}

get_counterfactual_focus_quarter <- function(config = CONFIG) {
  if (!is.null(config$counterfactual_focus_quarters) &&
      length(config$counterfactual_focus_quarters) > 0) {
    return(config$counterfactual_focus_quarters[[1]])
  }

  max(config$estimation_quarters)
}

#' Lowest-wage worker type per county from the baseline equilibrium.
#'
#' Returns the focus-quarter wage argmin keyed by county, using either the
#' supplied table or saved baseline wages. This avoids stale hardcoded mappings.
counterfactual_lowest_wage_types <- function(initial_wages = NULL,
                                             focus_quarter = NULL,
                                             config = CONFIG) {
  if (is.null(initial_wages)) {
    initial_wages <- read_counterfactual_rds(
      "13_initial_wages.rds",
      legacy_filenames = "13_initial_wages.rds",
      description = "baseline counterfactual wages",
      config = config
    )
  }
  if (is.null(focus_quarter)) {
    focus_quarter <- get_counterfactual_focus_quarter(config)
  }
  wage_cols <- paste0("w", seq_len(config$n_worker_types))
  iw <- data.table::as.data.table(initial_wages)
  slice <- iw[quarter_year == focus_quarter]

  out <- integer(0)
  for (cnty in as.character(config$counties)) {
    row <- slice[as.character(county) == cnty]
    if (nrow(row) != 1L) {
      stop("counterfactual_lowest_wage_types: expected exactly one baseline ",
           "wage row for county ", cnty, " at ", focus_quarter, "; got ",
           nrow(row), ".")
    }
    wages <- as.numeric(row[1L, wage_cols, with = FALSE])
    if (any(!is.finite(wages))) {
      stop("counterfactual_lowest_wage_types: baseline wages for county ",
           cnty, " at ", focus_quarter, " are not finite; re-run ",
           "13_counterfactual_prep.R before deriving the target type.")
    }
    out[cnty] <- which.min(wages)
  }
  out
}

## Read compiled warm-start wages, returning NULL when unavailable so the caller
## can use its standard initial guess.
read_counterfactual_warm_starts <- function(config = CONFIG) {
  path <- counterfactual_data_path("13_warm_start_wages.rds", config)
  if (!file.exists(path)) {
    return(NULL)
  }
  data.table::as.data.table(readRDS(path))
}

counterfactual_warm_start_for <- function(warm_table, cnty, qy,
                                          n_worker_types = CONFIG$n_worker_types) {
  if (is.null(warm_table) || nrow(warm_table) == 0L) return(NULL)
  qy_num <- suppressWarnings(as.numeric(qy))
  row <- warm_table[county == cnty &
                      (quarter_year == qy |
                         (is.finite(qy_num) & quarter_year == qy_num))]
  if (nrow(row) == 0L) return(NULL)
  as.numeric(unlist(
    row[1L, paste0("w", seq_len(n_worker_types)), with = FALSE],
    use.names = FALSE
  ))
}

## Read scenario-specific warm starts keyed by county, quarter, and solution
## type. Return NULL when the file is unavailable.
read_counterfactual_warm_start_table <- function(filename, config = CONFIG) {
  path <- counterfactual_data_path(filename, config)
  if (!file.exists(path)) return(NULL)
  data.table::as.data.table(readRDS(path))
}

## Sol_type-aware variant of counterfactual_warm_start_for(): filters the
## warm table by sol_type ("realloc" or "reorg") before doing the
## (county, quarter_year) lookup. Falls back to the no-sol_type behavior if
## the warm_table has no sol_type column (legacy / per-baseline use).
counterfactual_warm_start_by_sol_type <- function(warm_table, cnty, qy, sol_type,
                                                   n_worker_types = CONFIG$n_worker_types) {
  if (is.null(warm_table) || nrow(warm_table) == 0L) return(NULL)
  if ("sol_type" %in% names(warm_table)) {
    ## Compute the row mask OUTSIDE the data.table `[` i-expression: inside it a
    ## bare `sol_type` would bind to the sol_type COLUMN (masking this argument),
    ## making the filter `column == column` (always TRUE) and a silent no-op.
    keep <- warm_table[["sol_type"]] == sol_type
    matching <- warm_table[which(keep)]
  } else {
    matching <- warm_table
  }
  if (nrow(matching) == 0L) return(NULL)
  counterfactual_warm_start_for(matching, cnty, qy, n_worker_types)
}

new_counterfactual_wages_grid <- function(quarter_years, include_solution_type = TRUE,
                                          config = CONFIG) {
  if (include_solution_type) {
    wage_grid <- data.table(
      expand.grid(
        county = config$counties,
        quarter_year = quarter_years,
        sol_type = c("reorg", "realloc")
      )
    )
  } else {
    wage_grid <- data.table(
      expand.grid(
        county = config$counties,
        quarter_year = quarter_years
      )
    )
  }

  wage_grid[, fval := Inf]
  wage_grid[, converged := FALSE]
  wage_grid[, method := NA_character_]
  wage_grid[, termcd := NA_integer_]
  wage_grid[, message := NA_character_]
  wage_grid[, target_tol := NA_real_]
  for (idx in seq_len(config$n_worker_types)) {
    wage_grid[, (paste0("w", idx)) := Inf]
    wage_grid[, (paste0("resid_", idx)) := Inf]
  }

  wage_grid
}

build_counterfactual_structure_snapshot <- function(get_everything_fn, wage_table,
                                                    solution_type = NULL,
                                                    quarter_year = NULL,
                                                    config = CONFIG) {
  if (is.null(quarter_year)) {
    quarter_year <- get_counterfactual_focus_quarter(config)
  }
  target_quarter_year <- quarter_year

  structures <- vector(mode = "list", length = length(config$counties))
  names(structures) <- config$counties

  wage_cols <- paste0("w", seq_len(config$n_worker_types))
  wage_table <- data.table(wage_table)
  wage_table[, county := as.character(county)]

  for (cnty in config$counties) {
    slice <- wage_table[county == cnty & quarter_year == target_quarter_year]
    if (!is.null(solution_type)) {
      slice <- slice[sol_type == solution_type]
    }

    stopifnot(nrow(slice) == 1)
    wage_guess <- as.numeric(slice[, ..wage_cols])
    structures[[cnty]] <- get_everything_fn(wage_guess, cnty, quarter_year)
  }

  structures
}

counterfactual_assignment <- function(cost_matrix, alpha, gamma,
                                      innertol = CONFIG$innertol,
                                      config = CONFIG) {
  gamma <- counterfactual_effective_gamma(gamma, config)
  if (is.finite(gamma) && gamma > 0) {
    A <- exp(-cost_matrix / gamma)
    E <- rep(1 / config$n_worker_types, config$n_worker_types)
    A[A >= Inf] <- config$numeric_ceiling
    A[A <= 0] <- config$numeric_floor

    fxpt <- function(p) {
      C <- colSums(t(A) * alpha / colSums(A * p))
      p * C
    }

    ## Try a short fixed-point solve first, then warm-restart at the full cap
    ## when needed. Both paths target the same assignment fixed point.
    full_cap <- as.integer(config$counterfactual_fixedpoint_max_iter)
    cheap_cap <- as.integer(solver_value(
      config, "counterfactual_fixedpoint_max_iter_cheap", 1000L))
    if (cheap_cap > 0L && cheap_cap < full_cap) {
      r_cheap <- SQUAREM::squarem(
        E, fixptfn = fxpt,
        control = list(maxiter = cheap_cap, tol = innertol)
      )
      if (isTRUE(r_cheap$convergence)) {
        E <- r_cheap$par
      } else {
        r_full <- SQUAREM::squarem(
          r_cheap$par, fixptfn = fxpt,
          control = list(maxiter = full_cap, tol = innertol)
        )
        E <- r_full$par
      }
    } else {
      E <- SQUAREM::squarem(
        E, fixptfn = fxpt,
        control = list(maxiter = full_cap, tol = innertol)
      )$par
    }

    B <- t(t(A) * alpha / colSums(A * E)) * E
  } else if (identical(gamma, 0) || (!is.na(gamma) && gamma == 0)) {
    B <- matrix(0, ncol = config$n_task_types, nrow = config$n_worker_types)
    for (col in seq_len(config$n_task_types)) {
      B[which.min(cost_matrix[, col]), col] <- alpha[col]
    }
  } else {
    B <- matrix(0, ncol = config$n_task_types, nrow = config$n_worker_types)
    B[which.min(rowSums(t(t(cost_matrix) * alpha))), ] <- alpha
  }

  E <- rowSums(B)
  B[abs(B) < config$B_zero_threshold] <- 0

  list(B = B, E = E)
}

#' Spec-log helper used by the counterfactual scripts. Mirrors preamble.R's
#' definition so 13-19 don't need to redefine it locally.
counterfactual_spec_log <- function(x) {
  ifelse(x == 0 | is.nan(x), 0, log(x))
}

#' Build a per-firm summary record from a wage / theta / gamma triple.
#'
#' Wraps `counterfactual_assignment()` and computes the c_endog / q_endog /
#' s_index / E_i / B_<task>_<worker> fields the counterfactual scripts emit.
#' Optional flags select which fields appear in the result so 13-18 can use
#' the same helper despite their different output schemas.
#'
#' @param cost_matrix wage-adjusted skill cost matrix (worker x task).
#' @param alpha task-mix vector, length n_task_types.
#' @param gamma scalar coordination cost; pass `Inf` / `NA` for max frictions.
#' @param wage_guess wage vector, length n_worker_types.
#' @param new_theta optional task-skill matrix; required when `with_q = TRUE`
#'   or `with_swept_b = TRUE`.
#' @param innertol fixed-point tolerance.
#' @param with_s_index include the entropy index in the output.
#' @param with_b include `B_<task>_<worker>` columns from the assignment.
#' @param with_swept_b like `with_b`, but multiplies B by the column-min-
#'   subtracted theta to produce the productivity-output panel that
#'   `get_prod()` writes in 14-17.
#' @param config configuration list controlling dimensions and tolerances.
#' @return Named list ready to drop into a data.table assignment.
counterfactual_org_outputs <- function(cost_matrix, alpha, gamma, wage_guess,
                                       new_theta = NULL,
                                       innertol = CONFIG$innertol,
                                       with_s_index = FALSE,
                                       with_b = FALSE,
                                       with_swept_b = FALSE,
                                       config = CONFIG) {
  if ((with_swept_b || isTRUE(attr(new_theta, "needs_q"))) && is.null(new_theta)) {
    stop("counterfactual_org_outputs() requires new_theta when q is requested.")
  }

  assign <- counterfactual_assignment(cost_matrix, alpha, gamma, innertol, config)
  B <- assign$B
  E <- assign$E
  Brel <- t(t(B / E) / alpha)
  s_index <- sum(B * counterfactual_spec_log(Brel))
  cendog <- sum(E * wage_guess) +
    ifelse(is.finite(gamma), gamma * s_index, 0)
  qendog <- if (is.null(new_theta)) NA_real_ else sum(B * new_theta)

  out <- list(c_endog = cendog, q_endog = qendog)
  if (with_s_index) out$s_index <- s_index
  out <- c(out, setNames(as.list(E), counterfactual_e_field_names(config)))

  if (with_b || with_swept_b) {
    if (with_swept_b) {
      swept_theta <- sweep(new_theta, 2, apply(new_theta, 2, min), FUN = "-")
      B_out <- B * swept_theta
    } else {
      B_out <- B
    }
    out <- c(out,
             setNames(as.list(as.vector(B_out)),
                      counterfactual_b_field_names(config)))
  }

  out
}

#' Reconstruct an org summary from a saved B matrix (no fresh assignment).
#'
#' Implements the realloc branch of 14-17's `solve_reloc`: pull a saved
#' firm-level B (e.g. from `orig_struct`), recompute the cost / quality
#' summary at the new wage / gamma without re-solving the assignment.
counterfactual_org_outputs_from_b <- function(B, alpha, gamma, wage_guess,
                                              new_theta,
                                              with_s_index = FALSE,
                                              with_b = FALSE,
                                              with_swept_b = FALSE,
                                              config = CONFIG) {
  E <- rowSums(B)
  Brel <- t(t(B / E) / colSums(B))
  s_index <- sum(B * counterfactual_spec_log(Brel))
  cendog <- sum(E * wage_guess) +
    ifelse(is.finite(gamma), gamma * s_index, 0)
  qendog <- sum(B * new_theta)

  out <- list(c_endog = cendog, q_endog = qendog)
  if (with_s_index) out$s_index <- s_index
  out <- c(out, setNames(as.list(E), counterfactual_e_field_names(config)))

  if (with_b || with_swept_b) {
    if (with_swept_b) {
      swept_theta <- sweep(new_theta, 2, apply(new_theta, 2, min), FUN = "-")
      B_out <- B * swept_theta
    } else {
      B_out <- B
    }
    out <- c(out,
             setNames(as.list(as.vector(B_out)),
                      counterfactual_b_field_names(config)))
  }

  out
}

## Helper: apply a per-firm solve (counterfactual_org_outputs-shaped) to every
## row of `counter_res`, parallelising across cores when possible. Used by
## 13_'s solve_wages / eval_total_labor / compute_initial_prod_panel so the
## per-firm SQUAREM solves don't serialise across firms during the
## counterfactual_full_5d_retry ladder. Falls back to a per-row lapply when
## SLURM_CPUS_PER_TASK<=1 or on non-Linux hosts. solve_fn receives
## (alpha_vec, gamma_scalar) and must return a named list with all
## `output_fields` (scalar each).
counterfactual_apply_per_firm <- function(counter_res, solve_fn,
                                          output_fields, alpha_cols,
                                          gamma_col = "gamma_invert",
                                          config = CONFIG) {
  n <- nrow(counter_res)
  if (n == 0L) return(counter_res)
  alpha_mat <- as.matrix(counter_res[, ..alpha_cols])
  gammas <- counter_res[[gamma_col]]
  n_cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1")))
  if (is.na(n_cores) || n_cores < 1L) n_cores <- 1L
  use_par <- n_cores >= 2L && n >= 2L &&
    isTRUE(get_os() %in% c("linux", "macosx"))
  results <- if (use_par) {
    parallel::mclapply(seq_len(n), function(i) {
      solve_fn(alpha_mat[i, ], gammas[i])
    }, mc.cores = n_cores, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(n), function(i) solve_fn(alpha_mat[i, ], gammas[i]))
  }
  for (fld in output_fields) {
    counter_res[, (fld) := vapply(results, function(r) as.numeric(r[[fld]]), numeric(1))]
  }
  counter_res
}

counterfactual_effective_gamma <- function(gamma, config = CONFIG) {
  gamma_floor <- config$counterfactual_zero_gamma_floor
  if (is.null(gamma_floor) || !is.finite(gamma_floor) || gamma_floor <= 0) {
    return(gamma)
  }

  ifelse(!is.na(gamma) & gamma == 0, gamma_floor, gamma)
}

counterfactual_last_price_status <- new.env(parent = emptyenv())

counterfactual_bounded_exp <- function(x, config = CONFIG) {
  exp(pmin(
    pmax(x, log(config$numeric_floor)),
    log(config$numeric_ceiling)
  ))
}

counterfactual_lambertW0_exp <- function(log_x, config = CONFIG) {
  log_x[is.na(log_x)] <- log(config$numeric_floor)
  log_x[is.infinite(log_x) & log_x > 0] <- 1e6
  log_x[is.infinite(log_x) & log_x < 0] <- log(config$numeric_floor)

  out <- numeric(length(log_x))
  tiny <- log_x <= log(config$numeric_floor)
  regular <- !tiny & log_x < log(.Machine$double.xmax)
  large <- !tiny & !regular

  out[tiny] <- exp(log_x[tiny])
  out[regular] <- lamW::lambertW0(exp(log_x[regular]))

  if (any(large)) {
    L1 <- log_x[large]
    L2 <- log(L1)
    out[large] <- L1 - L2 + L2 / L1 +
      L2 * (-2 + L2) / (2 * L1^2)
  }

  pmax(out, config$numeric_floor)
}

counterfactual_logit_shares <- function(Q, price, wgt, rho, config = CONFIG) {
  utility <- as.numeric(Q + rho * price)
  if (!all(is.finite(c(utility, wgt)))) {
    return(rep(NA_real_, length(utility)))
  }

  shift <- max(c(0, utility))
  numerator <- exp(pmax(utility - shift, log(config$numeric_floor)))
  denominator <- exp(-shift) + sum(wgt * numerator)
  numerator / pmax(denominator, config$numeric_floor)
}

counterfactual_best_response_prices <- function(p0, Q, C, wgt, rho,
                                                outertol = CONFIG$outertol,
                                                label = NULL,
                                                config = CONFIG) {
  old_p <- p0
  converged <- FALSE
  nonfinite <- FALSE
  max_iter <- config$counterfactual_price_max_iter

  for (iter in seq_len(max_iter)) {
    if (!all(is.finite(c(old_p, Q, C, wgt, rho)))) {
      nonfinite <- TRUE
      new_p <- p0
      break
    }

    demand_index <- counterfactual_bounded_exp(Q + rho * old_p, config)
    denominator <- 1 + sum(wgt * demand_index) - demand_index
    denominator <- pmax(denominator, config$numeric_floor)
    log_lambert_arg <- -1 + Q + rho * C - log(denominator)

    new_p <- -1 / rho + C -
      counterfactual_lambertW0_exp(log_lambert_arg, config) / rho

    if (!all(is.finite(new_p))) {
      nonfinite <- TRUE
      new_p <- old_p
      break
    }

    if (all(abs(new_p - old_p) < outertol)) {
      converged <- TRUE
      break
    }

    old_p <- new_p
  }

  status <- list(
    converged = converged,
    iterations = iter,
    max_iter = max_iter,
    nonfinite = nonfinite,
    label = label
  )
  counterfactual_last_price_status$status <- status

  if (!converged || nonfinite) {
    warning(
      "Counterfactual price solver did not converge",
      if (!is.null(label)) paste0(" for ", label),
      ": iterations=", iter,
      ", nonfinite=", nonfinite,
      call. = FALSE
    )
  }

  attr(new_p, "price_status") <- status
  new_p
}

## Module-level store for the current cell's per-worker-type labor weights
## (target-labor shares). Set by counterfactual_labor_gap() on every residual
## evaluation and read by counterfactual_residual_norm_lw() / the acceptance
## gate. Reference-semantics env so it updates in place without <<-. Safe because
## the wage-market solve for one (county, quarter) cell is sequential (only the
## inner org-solve parallelizes per firm, in the parent process).
.cf_convergence_state <- new.env(parent = emptyenv())

counterfactual_labor_gap <- function(new_total_labor, total_labor, cnty, qy,
                                     scale = "log", config = CONFIG) {
  target_labor <- total_labor[
    county == cnty & quarter_year == qy,
    -c("county", "quarter_year")
  ]
  stopifnot(nrow(new_total_labor) == 1)
  stopifnot(nrow(target_labor) == 1)

  new_labor <- as.numeric(as.matrix(new_total_labor))
  target_labor <- as.numeric(as.matrix(target_labor))

  ## Record the labor-share weights for this cell so the labor-weighted
  ## acceptance gate can reweight the residual by where labor actually is.
  .cf_convergence_state$labor_weights <- {
    pos <- pmax(abs(target_labor), config$numeric_floor)
    pos / sum(pos)
  }

  if (identical(scale, "log")) {
    labor_clearing <- log(pmax(new_labor, config$numeric_floor)) -
      log(pmax(target_labor, config$numeric_floor))
  } else if (identical(scale, "relative")) {
    labor_clearing <- (new_labor - target_labor) /
      pmax(abs(target_labor), config$numeric_floor)
  } else if (identical(scale, "raw")) {
    labor_clearing <- new_labor - target_labor
  } else {
    stop("Unknown counterfactual labor-gap scale: ", scale)
  }

  names(labor_clearing) <- paste0(
    cnty,
    "-",
    qy,
    "-",
    seq_len(config$n_worker_types)
  )

  labor_clearing
}

counterfactual_residual_norm <- function(residual) {
  residual <- as.numeric(residual)
  if (!all(is.finite(residual))) {
    return(Inf)
  }

  max(abs(residual))
}

## Labor-share-weighted mean |residual| using the weights recorded by the most
## recent counterfactual_labor_gap() call (same cell as `residual`). Falls back
## to max|abs| when weights are unavailable or mis-sized so it can never be
## looser than the plain norm in that degenerate case.
counterfactual_residual_norm_lw <- function(residual) {
  residual <- as.numeric(residual)
  if (!all(is.finite(residual))) {
    return(Inf)
  }
  w <- .cf_convergence_state$labor_weights
  if (is.null(w) || length(w) != length(residual)) {
    return(max(abs(residual)))
  }
  sum(w * abs(residual))
}

## ---------------------------------------------------------------------------
## Wage coordinates for the market-clearing solvers.
##
## The model determines wages only up to a common additive constant per
## market. Every firm's labor shares sum to one, so adding a constant to all
## wages raises each firm's wage bill by exactly that constant times its labor
## per customer, and the cost residual (cost_exo, built in
## 13_counterfactual_prep.R) is defined net of the wage bill. Wages are
## therefore stored relative to the baseline parameter wage of skill set 1
## (normalized to zero) and may take either sign.
##
## The solvers work in the affine coordinates x = (w - ref) / s, where ref is
## the solve's starting wage vector and s_k = (ref_k - min(ref)) + wage_scale.
## Shifting every wage by a constant leaves x unchanged, so each solve is
## exactly invariant to the normalization. s plays the role the wage level
## played under log-wage coordinates: a unit step in x moves a wage by its
## distance above the cheapest skill set plus wage_scale dollars. wage_scale
## defaults to config$counterfactual_wage_scale; the counterfactual scripts
## pass 1/|rho|, the price change that moves a customer's utility by one unit.
## ---------------------------------------------------------------------------
counterfactual_wage_scale <- function(rho = NULL, config = CONFIG) {
  default <- solver_value(config, "counterfactual_wage_scale", 25)
  if (is.null(rho) || length(rho) != 1L || !is.finite(rho) || rho == 0) {
    return(default)
  }
  1 / abs(as.numeric(rho))
}

counterfactual_wage_coords <- function(ref, wage_scale = NULL, config = CONFIG) {
  ref <- as.numeric(ref)
  stopifnot(length(ref) > 0L, all(is.finite(ref)))
  if (is.null(wage_scale)) {
    wage_scale <- counterfactual_wage_scale(NULL, config)
  }
  wage_scale <- as.numeric(wage_scale)
  stopifnot(length(wage_scale) == 1L, is.finite(wage_scale), wage_scale > 0)
  s <- (ref - min(ref)) + wage_scale
  list(
    ref = ref,
    scale = s,
    to_x = function(w) (as.numeric(w) - ref) / s,
    to_w = function(x) ref + s * as.numeric(x)
  )
}

counterfactual_evaluate_wage_solution <- function(fn, par) {
  if (is.null(par) || !all(is.finite(par))) {
    residual <- rep(Inf, CONFIG$n_worker_types)
    return(list(norm = Inf, norm_lw = Inf, residual = residual))
  }

  residual <- tryCatch(as.numeric(fn(par)), error = function(e) rep(Inf, CONFIG$n_worker_types))
  list(norm = counterfactual_residual_norm(residual),
       norm_lw = counterfactual_residual_norm_lw(residual),
       residual = residual)
}

counterfactual_safe_wage_fn <- function(fn, config = CONFIG) {
  force(fn)
  function(wages) {
    if (is.null(wages) ||
        length(wages) != config$n_worker_types ||
        !all(is.finite(wages))) {
      return(rep(1e6, config$n_worker_types))
    }

    residual <- tryCatch(
      as.numeric(fn(wages)),
      error = function(e) rep(1e6, config$n_worker_types)
    )

    if (length(residual) != config$n_worker_types ||
        !all(is.finite(residual))) {
      return(rep(1e6, config$n_worker_types))
    }

    residual
  }
}

counterfactual_candidate_result <- function(fn, par, method, message = NULL,
                                           termcd = NA_integer_) {
  eval <- counterfactual_evaluate_wage_solution(fn, par)
  ## stats::optim() returns $message = NULL for Nelder-Mead (and L-BFGS-B
  ## when no diagnostic applies); as.character(NULL) is character(0), which
  ## later crashes data.table::set() in counterfactual_store_wage_solution.
  ## Coerce zero-length / NULL to NA_character_ at the construction boundary.
  if (is.null(message) || length(message) == 0L) message <- NA_character_
  list(
    par = as.numeric(par),
    residual = eval$norm,
    residual_lw = eval$norm_lw,
    residual_components = eval$residual,
    method = method,
    termcd = termcd,
    message = message
  )
}

counterfactual_better_result <- function(candidate, incumbent) {
  if (is.null(incumbent)) {
    return(TRUE)
  }
  is.finite(candidate$residual) && candidate$residual < incumbent$residual
}

## Acceptance gate. A result counts as cleared if max|r| <= target_tol (every
## market clears) OR, when config$counterfactual_convergence_metric ==
## "labor_weighted", if the labor-share-weighted mean |r| <= target_tol. The
## solver still RANKS candidates by max|r| (counterfactual_better_result), so
## this only changes when a solve is allowed to STOP -- not which wages it seeks.
counterfactual_is_cleared <- function(result, target_tol, config = CONFIG) {
  if (is.null(result) || !is.finite(result$residual)) {
    return(FALSE)
  }
  if (result$residual <= target_tol) {
    return(TRUE)
  }
  if (identical(tolower(config$counterfactual_convergence_metric), "labor_weighted") &&
      !is.null(result$residual_lw) && is.finite(result$residual_lw) &&
      result$residual_lw <= target_tol) {
    return(TRUE)
  }
  FALSE
}

counterfactual_stable_seed <- function(label = NULL, salt = 0L) {
  label <- if (is.null(label)) "" else paste(as.character(label), collapse = " ")
  code_points <- utf8ToInt(label)
  if (length(code_points) == 0L) {
    code_points <- 0L
  }
  raw_seed <- 20260516 + as.integer(salt) +
    sum((seq_along(code_points) * code_points) %% .Machine$integer.max)
  seed <- as.integer(raw_seed %% .Machine$integer.max)
  if (is.na(seed) || seed <= 0L) 1L else seed
}

counterfactual_preserve_rng <- function() {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }
}

counterfactual_multistarts <- function(start, additional_starts = list(),
                                       wage_scale = NULL, config = CONFIG) {
  start <- as.numeric(start)
  coords <- counterfactual_wage_coords(start, wage_scale, config)
  ## A quarter-step either way in solver coordinates (the level-free analogue
  ## of the old 0.75x / 1.25x wage multiples), plus a fixed dollar tilt.
  starts <- c(
    list(start),
    list(coords$to_w(rep(-0.25, length(start))),
         coords$to_w(rep(0.25, length(start)))),
    list(start + c(-5, -2, 0, 2, 5)),
    additional_starts
  )

  unique_starts <- list()
  seen <- character(0)
  for (candidate in starts) {
    candidate <- as.numeric(candidate)
    key <- paste(round(candidate, 8), collapse = "|")
    if (!key %in% seen && length(candidate) == config$n_worker_types &&
        all(is.finite(candidate))) {
      unique_starts[[length(unique_starts) + 1]] <- candidate
      seen <- c(seen, key)
    }
  }

  unique_starts
}

counterfactual_protected_worker_starts <- function(..., target_labor,
                                                   wage_scale = NULL,
                                                   config = CONFIG) {
  starts <- list(...)
  starts <- starts[!vapply(starts, is.null, logical(1))]
  starts <- lapply(starts, as.numeric)
  starts <- starts[vapply(starts, function(x) {
    length(x) == config$n_worker_types && all(is.finite(x))
  }, logical(1))]

  if (length(starts) == 0) {
    return(list())
  }

  target_labor <- as.numeric(target_labor)
  positive_types <- which(target_labor > config$numeric_floor)
  zero_types <- setdiff(seq_len(config$n_worker_types), positive_types)
  if (length(positive_types) == 0 || length(zero_types) == 0) {
    return(list())
  }

  ## Wage heights are measured from the cheapest skill set (not from zero), so
  ## the construction does not depend on the wage normalization.
  base <- Reduce(pmax, starts)
  if (is.null(wage_scale)) wage_scale <- counterfactual_wage_scale(NULL, config)
  min_wage <- min(base, na.rm = TRUE)
  wage_span <- (max(base, na.rm = TRUE) - min_wage) + wage_scale
  protected_starts <- list()
  for (positive_type in positive_types) {
    for (positive_multiplier in c(0.4, 0.6)) {
      for (zero_multiplier in c(1.0, 1.5)) {
        candidate <- base
        candidate[positive_type] <- max(
          candidate[positive_type],
          min_wage + wage_span * positive_multiplier
        )
        candidate[zero_types] <- pmax(
          candidate[zero_types],
          min_wage + wage_span * zero_multiplier + seq_along(zero_types) - 1
        )
        protected_starts[[length(protected_starts) + 1]] <- candidate
      }
    }
  }

  protected_starts
}

counterfactual_solve_wage_market <- function(fn, start, label = NULL,
                                             additional_starts = list(),
                                             target_tol = CONFIG$counterfactual_wage_tol,
                                             nleqslv_control = list(),
                                             bb_control = list(),
                                             use_homotopy = TRUE,
                                             wage_scale = NULL,
                                             config = CONFIG) {
  fn <- counterfactual_safe_wage_fn(fn, config)
  start <- as.numeric(start)
  coords <- counterfactual_wage_coords(start, wage_scale, config)
  solve_x <- function(x) fn(coords$to_w(x))

  ## Optional top-level coordinate-descent route. Seed it only from `start` so
  ## auxiliary multistarts cannot displace a stronger primary warm start.
  if (use_homotopy && isTRUE(config$counterfactual_coord_descent_first)) {
    cd_seed <- start
    ## First polish the primary seed alone with the standard Broyden controls.
    cd_best <- counterfactual_candidate_result(
      fn, cd_seed, "coord_first_seed",
      if (is.null(label)) "coord_first seed" else paste(label, "coord_first seed"))
    nl <- tryCatch(
      nleqslv::nleqslv(
        coords$to_x(cd_seed), solve_x,
        method = "Broyden", global = "dbldog",
        control = list(xtol = 1e-10, ftol = 1e-8,
                       maxit = config$counterfactual_nleqslv_maxit,
                       allowSingular = TRUE, cndtol = 1e-12, trace = 0)),
      error = function(e) NULL)
    if (!is.null(nl)) {
      nlc <- counterfactual_candidate_result(
        fn, coords$to_w(nl$x), "coord_first_nleqslv",
        as.character(nl$message), as.integer(nl$termcd))
      if (counterfactual_better_result(nlc, cd_best)) cd_best <- nlc
    }
    if (counterfactual_is_cleared(cd_best, target_tol, config)) {
      cd_best$converged <- TRUE
      cd_best$target_tol <- target_tol
      return(cd_best)
    }
    ## If polishing does not clear the market, seed the full fallback ladder
    ## from its lowest-residual candidate.
    cd_result <- tryCatch(
      counterfactual_full_5d_retry(
        fn = fn, start_par = cd_best$par,
        target_tol = target_tol, wage_scale = wage_scale, config = config,
        label = if (is.null(label)) "coord_first" else paste(label, "coord_first")),
      error = function(e) {
        warning("counterfactual coord_descent_first failed",
                if (!is.null(label)) paste0(" for ", label), ": ",
                conditionMessage(e), call. = FALSE)
        NULL
      })
    if (!is.null(cd_result)) {
      if (counterfactual_better_result(cd_best, cd_result)) cd_result <- cd_best
      cd_result$converged <- counterfactual_is_cleared(cd_result, target_tol, config)
      cd_result$target_tol <- target_tol
      return(cd_result)
    }
    ## full_5d_retry itself errored: fall through to the legacy multistart path.
  }

  starts <- counterfactual_multistarts(start, additional_starts, wage_scale, config)
  best_result <- NULL

  for (idx in seq_along(starts)) {
    this_start <- starts[[idx]]
    start_label <- if (is.null(label)) {
      paste0("start ", idx)
    } else {
      paste0(label, " start ", idx)
    }

    start_result <- counterfactual_candidate_result(fn, this_start, "start", start_label)
    if (counterfactual_better_result(start_result, best_result)) {
      best_result <- start_result
    }

    control <- modifyList(
      list(
        xtol = 1e-10,
        ftol = 1e-8,
        maxit = config$counterfactual_nleqslv_maxit,
        cndtol = 1e-12,
        allowSingular = TRUE,
        trace = 0L
      ),
      nleqslv_control
    )

    nleqslv_result <- tryCatch(
      nleqslv::nleqslv(
        x = coords$to_x(this_start),
        fn = solve_x,
        method = "Broyden",
        global = "dbldog",
        control = control
      ),
      error = function(e) {
        warning("nleqslv failed", if (!is.null(label)) paste0(" for ", label), ": ",
                conditionMessage(e), call. = FALSE)
        NULL
      }
    )

    if (!is.null(nleqslv_result)) {
      candidate <- counterfactual_candidate_result(
        fn,
        coords$to_w(nleqslv_result$x),
        "nleqslv",
        nleqslv_result$message,
        nleqslv_result$termcd
      )
      if (counterfactual_better_result(candidate, best_result)) {
        best_result <- candidate
      }
    }
  }

  if (is.null(best_result)) {
    best_result <- counterfactual_candidate_result(fn, start, "failed", "no feasible start")
  }

  if (use_homotopy &&
      (!is.finite(best_result$residual) || best_result$residual > target_tol)) {
    ## Continuation from "stay at the start" (coords$to_x(w) = 0 at w = start)
    ## to the full labor-clearing system.
    homotopy_start <- best_result$par

    for (lambda in c(0.25, 0.5, 0.75, 1)) {
      homotopy_fn <- function(wages) {
        lambda * fn(wages) + (1 - lambda) * coords$to_x(wages)
      }
      homotopy_result <- counterfactual_solve_wage_market(
        homotopy_fn,
        homotopy_start,
        label = paste(label, "homotopy", lambda),
        additional_starts = list(),
        target_tol = target_tol,
        nleqslv_control = nleqslv_control,
        bb_control = bb_control,
        use_homotopy = FALSE,
        wage_scale = wage_scale,
        config = config
      )

      true_candidate <- counterfactual_candidate_result(
        fn,
        homotopy_result$par,
        paste0("homotopy_", lambda, "+", homotopy_result$method),
        "generic continuation toward full labor-clearing equation"
      )
      if (counterfactual_better_result(true_candidate, best_result)) {
        best_result <- true_candidate
        homotopy_start <- true_candidate$par
      } else {
        homotopy_start <- homotopy_result$par
      }

      if (is.finite(best_result$residual) && best_result$residual <= target_tol) {
        break
      }
    }
  }

  if (!is.finite(best_result$residual) || best_result$residual > target_tol) {
    bb_control <- modifyList(
      list(
        maxit = config$counterfactual_bbsolve_maxit,
        trace = FALSE,
        NM = TRUE,
        noimp = 100,
        tol = min(target_tol, 1e-8),
        M = c(10, 2, 15, 5, 20)
      ),
      bb_control
    )

    bb_start <- coords$to_x(best_result$par)
    bb_result <- tryCatch(
      BB::BBsolve(bb_start, solve_x, control = bb_control),
      error = function(e) {
        warning("BBsolve fallback failed",
                if (!is.null(label)) paste0(" for ", label), ": ",
                conditionMessage(e), call. = FALSE)
        NULL
      }
    )

    if (!is.null(bb_result) &&
        !is.null(bb_result$par) &&
        all(is.finite(bb_result$par))) {
      bb_par <- coords$to_w(bb_result$par)
      candidate <- counterfactual_candidate_result(
        fn,
        bb_par,
        "BBsolve_fallback",
        "BBsolve fallback after residual above target"
      )
      if (counterfactual_better_result(candidate, best_result)) {
        best_result <- candidate
      }
    }
  }

  if (!is.finite(best_result$residual) || best_result$residual > target_tol) {
    broyden_start <- coords$to_x(best_result$par)
    broyden_result <- tryCatch(
      pracma::broyden(
        solve_x,
        broyden_start,
        maxiter = config$counterfactual_broyden_maxit
      ),
      error = function(e) {
        warning("broyden polish failed",
                if (!is.null(label)) paste0(" for ", label), ": ",
                conditionMessage(e), call. = FALSE)
        NULL
      }
    )

    if (!is.null(broyden_result) &&
        !is.null(broyden_result$zero) &&
        all(is.finite(broyden_result$zero))) {
      broyden_par <- coords$to_w(broyden_result$zero)
      candidate <- counterfactual_candidate_result(
        fn,
        broyden_par,
        paste(best_result$method, "broyden_polish", sep = "+"),
        "broyden polish after residual above target"
      )
      if (counterfactual_better_result(candidate, best_result)) {
        best_result <- candidate
      }
    }
  }

  ## Escalate the top-level solve when max|r| exceeds tolerance, giving thin
  ## worker types a strict polish before labor-weighted acceptance is applied.
  if (use_homotopy &&
      (!is.finite(best_result$residual) || best_result$residual > target_tol)) {
    fb_label <- if (is.null(label)) "solve_wage_market full_5d" else paste(label, "full_5d")
    fb_result <- tryCatch(
      counterfactual_full_5d_retry(
        fn          = fn,
        start_par   = best_result$par,
        label       = fb_label,
        target_tol  = target_tol,
        wage_scale  = wage_scale,
        config      = config
      ),
      error = function(e) {
        warning("counterfactual_full_5d_retry failed",
                if (!is.null(label)) paste0(" for ", label), ": ",
                conditionMessage(e), call. = FALSE)
        NULL
      }
    )
    if (!is.null(fb_result) && counterfactual_better_result(fb_result, best_result)) {
      best_result <- fb_result
    }
  }

  best_result$converged <- counterfactual_is_cleared(best_result, target_tol, config)
  best_result$target_tol <- target_tol
  best_result
}

#' PSO + Nelder-Mead wage solver for the counterfactual pipeline.
#'
#' Mirrors `estimate_wage_parameters_pso` (utils/structural_solver.R) but for
#' a single (county, quarter) labor-clearing problem rather than a per-county
#' GMM moment sweep:
#'   - search runs in the level-free solver coordinates of
#'     counterfactual_wage_coords() (wages may take either sign);
#'   - cold-start PSO over [-halfwidth, +halfwidth]^n_worker_types;
#'   - two Nelder-Mead polishes: one from the PSO best, one from the seed;
#'   - candidate = lowest of {pso, polish_pso, polish_seed};
#'   - acceptance gate: if the candidate's sum-of-squared residuals exceeds the
#'     seed's, revert to the seed (the "minimizer cannot make things worse than
#'     the start" guarantee from the estimation analogue).
#'
#' Returns the same record shape as `counterfactual_solve_wage_market` so it is
#' a drop-in replacement at the `counterfactual_store_wage_solution` boundary.
counterfactual_solve_wage_market_pso <- function(fn, start, label = NULL,
                                                 target_tol = CONFIG$counterfactual_wage_tol,
                                                 wage_scale = NULL,
                                                 config = CONFIG) {
  start <- as.numeric(start)
  coords <- counterfactual_wage_coords(start, wage_scale, config)
  d <- length(start)
  failure_penalty <- solver_value(config, "optimizer_failure_penalty", 1e6)

  fn_safe <- counterfactual_safe_wage_fn(fn, config)

  objective_ssq <- function(x) {
    if (!all(is.finite(x))) return(failure_penalty)
    w <- coords$to_w(x)
    if (!all(is.finite(w))) return(failure_penalty)
    residual <- tryCatch(as.numeric(fn_safe(w)), error = function(e) NULL)
    if (is.null(residual) || length(residual) != d || any(!is.finite(residual))) {
      return(failure_penalty)
    }
    sum(residual^2)
  }

  start_x <- coords$to_x(start)
  start_objective <- objective_ssq(start_x)

  n_particles <- solver_value(config, "pso_n_particles", 40L)
  n_iter <- solver_value(config, "pso_n_iter", 100L)
  halfwidth <- solver_value(config, "counterfactual_pso_log_halfwidth", 6)
  parscale_x <- solver_value(config, "counterfactual_pso_log_parscale", 1)
  w_inertia <- solver_value(config, "pso_w", 0.7)
  c1 <- solver_value(config, "pso_c1", 1.5)
  c2 <- solver_value(config, "pso_c2", 1.5)
  pso_trace <- solver_value(config, "min_optim_trace", 0L)
  polish_method <- solver_value(config, "pso_polish_method", "Nelder-Mead")
  polish_maxit <- solver_value(config, "min_optim_maxit", 5000L)
  reltol <- solver_value(config, "min_optim_reltol", config$obj_tol)

  lower <- rep(-halfwidth, d); upper <- rep(halfwidth, d)
  pso_label <- if (is.null(label)) "counterfactual" else label
  message(sprintf(
    "PSO wage solve %s: %d particles x %d iter, solver-coordinate box +/- %g, cold start.",
    pso_label, n_particles, n_iter, halfwidth
  ))

  ## Deterministic, parallel-safe seeding for the (currently latent) PSO wage
  ## path: key the RNG to the cell label so any future caller is reproducible
  ## across runs and core counts; restore the caller's stream on exit so this
  ## never leaks. Mirrors the seed idiom in counterfactual_full_5d_retry.
  restore_pso_rng <- counterfactual_preserve_rng()
  on.exit(restore_pso_rng(), add = TRUE)
  set.seed(counterfactual_stable_seed(pso_label, 43L))

  pso_res <- pso_solve(
    objective_ssq, lower, upper,
    seed_particle = NULL,
    n_particles = n_particles, n_iter = n_iter,
    w = w_inertia, c1 = c1, c2 = c2, trace = pso_trace,
    label = pso_label
  )

  polish_pso <- tryCatch(
    stats::optim(
      par = pso_res$par, fn = objective_ssq,
      method = polish_method,
      control = list(parscale = rep(parscale_x, d),
                     maxit = polish_maxit, reltol = reltol,
                     trace = pso_trace)
    ),
    error = function(e) {
      warning("PSO->polish failed", if (!is.null(label)) paste0(" for ", label), ": ",
              conditionMessage(e), call. = FALSE)
      list(par = pso_res$par, value = pso_res$value, convergence = -1L)
    }
  )

  polish_seed <- tryCatch(
    stats::optim(
      par = start_x, fn = objective_ssq,
      method = polish_method,
      control = list(parscale = rep(parscale_x, d),
                     maxit = polish_maxit, reltol = reltol,
                     trace = pso_trace)
    ),
    error = function(e) {
      warning("seed->polish failed", if (!is.null(label)) paste0(" for ", label), ": ",
              conditionMessage(e), call. = FALSE)
      list(par = start_x, value = start_objective, convergence = -1L)
    }
  )

  candidates <- list(
    pso         = list(par = pso_res$par,     value = pso_res$value),
    polish_pso  = list(par = polish_pso$par,  value = polish_pso$value),
    polish_seed = list(par = polish_seed$par, value = polish_seed$value)
  )
  cand_values <- vapply(candidates, function(x) x$value, numeric(1))
  best_label <- names(cand_values)[which.min(cand_values)]
  best_par_x <- candidates[[best_label]]$par
  best_value <- candidates[[best_label]]$value

  message(sprintf(
    "PSO wage solve %s done: pso=%.6g  polish_pso=%.6g  polish_seed=%.6g  best=%.6g (%s)",
    pso_label, pso_res$value, polish_pso$value, polish_seed$value,
    best_value, best_label
  ))

  accepted <- is.finite(best_value) &&
    best_value <= start_objective * (1 + sqrt(.Machine$double.eps))
  if (!accepted) {
    warning(
      "Rejected PSO counterfactual wage solve ", pso_label,
      " because the minimum sum-of-squared residuals did not improve on the start. ",
      "start=", signif(start_objective, 6),
      ", candidate=", signif(best_value, 6),
      call. = FALSE
    )
    best_par_x <- start_x
    best_value <- start_objective
    best_label <- "start_revert"
  }

  best_par <- coords$to_w(best_par_x)
  result <- counterfactual_candidate_result(
    fn_safe, best_par,
    method = best_label,
    message = sprintf("PSO+polish (ssq=%.6g, start_ssq=%.6g, accepted=%s)",
                      best_value, start_objective, accepted),
    termcd = if (isTRUE(accepted)) 0L else 1L
  )
  result$pso_value <- pso_res$value
  result$polish_pso_value <- polish_pso$value
  result$polish_seed_value <- polish_seed$value
  result$start_objective <- start_objective
  result$candidate_objective <- best_value
  result$accepted <- accepted
  result$converged <- is.finite(result$residual) && result$residual <= target_tol
  result$target_tol <- target_tol
  result
}

#' BBsolve-based wage solver for the counterfactual labor-clearing problem.
#'
#' Tries BB::BBsolve twice from the same seed: once without Nelder-Mead polish
#' (works for markets where the spectral step finds the root cleanly --
#' empirically 17031 converges to ~1e-9 in ~2s with this) and once with NM
#' polish (works for markets where the spectral residual gets stuck near the
#' basin but NM polish closes the gap -- empirically 36061 converges to
#' ~1e-8 with this). Returns whichever attempt has the smaller residual norm.
#'
#' For markets where neither attempt converges to target_tol (empirically:
#' 6037 in the JMP), the residual vector is reported so callers can apply a
#' partial-alignment fall-back (drop the worst residual component, fix the
#' corresponding wage, and re-anchor that target to the model's prediction
#' at the converged wages).
counterfactual_solve_wage_market_bbsolve <- function(fn, start, label = NULL,
                                                     target_tol = CONFIG$counterfactual_wage_tol,
                                                     wage_scale = NULL,
                                                     config = CONFIG) {
  start <- as.numeric(start)
  coords <- counterfactual_wage_coords(start, wage_scale, config)
  fn_safe <- counterfactual_safe_wage_fn(fn, config)
  fn_x <- function(x) as.numeric(fn_safe(coords$to_w(x)))
  start_x <- coords$to_x(start)

  start_label <- if (is.null(label)) "initial seed" else paste0(label, " initial seed")
  best_result <- counterfactual_candidate_result(fn_safe, start, "start", start_label)

  for (use_NM in c(FALSE, TRUE)) {
    res <- tryCatch(
      BB::BBsolve(
        par = start_x,
        fn = fn_x,
        control = list(
          maxit = config$counterfactual_bbsolve_maxit,
          tol = min(target_tol, 1e-8),
          trace = FALSE,
          NM = use_NM,
          noimp = 100
        ),
        quiet = TRUE
      ),
      error = function(e) {
        warning(
          "BBsolve (NM=", use_NM, ") failed",
          if (!is.null(label)) paste0(" for ", label), ": ",
          conditionMessage(e),
          call. = FALSE
        )
        NULL
      }
    )

    if (!is.null(res) &&
        !is.null(res$par) &&
        all(is.finite(res$par))) {
      res_par <- coords$to_w(res$par)
      cand <- counterfactual_candidate_result(
        fn_safe,
        res_par,
        method = paste0("bbsolve_NM=", use_NM),
        message = if (is.null(res$message)) NA_character_ else as.character(res$message),
        termcd = as.integer(if (is.null(res$convergence)) NA_integer_ else res$convergence)
      )
      if (counterfactual_better_result(cand, best_result)) {
        best_result <- cand
      }
    }
  }

  best_result$converged <- counterfactual_is_cleared(best_result, target_tol, config)
  best_result$target_tol <- target_tol
  best_result
}

#' Full-5D wage solver fallback. Tries multistart nleqslv (Broyden+dbldog,
#' Newton+dbldog, Broyden+qline) and minimizer-based attempts (L-BFGS-B and
#' Nelder-Mead on the SSR of all five labor-clearing residuals), then a
#' global PSO search on SSR. Never drops a residual; never fixes a wage.
#' Returns the same shape as counterfactual_solve_wage_market_bbsolve.
counterfactual_full_5d_retry <- function(fn, start_par, label = NULL,
                                         target_tol = CONFIG$counterfactual_wage_tol,
                                         wage_scale = NULL,
                                         config = CONFIG) {
  restore_rng <- counterfactual_preserve_rng()
  on.exit(restore_rng(), add = TRUE)
  fn_safe <- counterfactual_safe_wage_fn(fn, config)
  start_par <- as.numeric(start_par)
  coords <- counterfactual_wage_coords(start_par, wage_scale, config)
  best_result <- counterfactual_candidate_result(
    fn_safe, start_par, "fallback_seed",
    if (is.null(label)) "seed" else paste0(label, " fallback seed")
  )
  x_start <- coords$to_x(start_par)
  fn_x_root <- function(x) as.numeric(fn_safe(coords$to_w(x)))
  ssr_x     <- function(x) sum(fn_x_root(x)^2)

  take <- function(name, par_x, message = NULL, termcd = NA_integer_) {
    par_lin <- coords$to_w(par_x)
    cand <- counterfactual_candidate_result(fn_safe, par_lin, name, message, termcd)
    if (counterfactual_better_result(cand, best_result)) {
      best_result <<- cand
      base::message(sprintf(
        "    [%s] %s: NEW best  residual=%.6g  components=[%s]",
        if (is.null(label)) "fallback" else label, name,
        cand$residual,
        paste(signif(cand$residual_components, 4), collapse = ", ")
      ))
    } else {
      base::message(sprintf(
        "    [%s] %s: residual=%.6g  (no improvement; best=%.6g)",
        if (is.null(label)) "fallback" else label, name,
        cand$residual, best_result$residual
      ))
    }
  }

  ## Solver phases use max|r|; labor-weighted acceptance is checked separately
  ## after coordinate descent and for the final convergence flag.
  cleared <- function() {
    is.finite(best_result$residual) && best_result$residual <= target_tol
  }

  ## Build the multistart starting set: the seed plus Gaussian perturbations
  ## around it in solver coordinates. The "running best" is always prepended fresh at
  ## the start of each method, so each subsequent method begins from the
  ## cumulative best found so far. This implements feed-forward across
  ## methods: rootfinders refine over each other's basins, and the minimizers
  ## then polish from the best basin discovered.
  n_starts    <- solver_value(config, "counterfactual_fallback_multistarts", 5L)
  perturb_sd  <- solver_value(config, "counterfactual_fallback_perturb_log_sd", 0.5)
  seed_base   <- counterfactual_stable_seed(label)
  set.seed(seed_base)
  perturbation_set <- list(x_start)
  for (i in seq_len(max(0L, as.integer(n_starts) - 1L))) {
    perturbation_set[[i + 1L]] <- x_start +
      stats::rnorm(length(x_start), 0, perturb_sd)
  }

  ## Returns the start list for a method: running best (live), then the
  ## perturbations. Deduped so we don't repeat the BBsolve seed when it
  ## happens to coincide with the running best.
  current_starts <- function() {
    running_best_x <- coords$to_x(best_result$par)
    c(list(running_best_x), perturbation_set)
  }

  run_nleqslv <- function(method, global_method, tag) {
    base::message(sprintf(
      "  [%s] === %s phase (multistart=%d, includes running best) ===",
      if (is.null(label)) "fallback" else label, tag,
      length(current_starts())
    ))
    starts <- current_starts()
    for (i in seq_along(starts)) {
      if (cleared()) return(invisible())
      res <- tryCatch(
        nleqslv::nleqslv(
          starts[[i]], fn_x_root, method = method, global = global_method,
          control = list(xtol = 1e-12, ftol = 1e-10,
                         maxit = config$counterfactual_nleqslv_maxit,
                         allowSingular = TRUE, cndtol = 1e-14, trace = 0)
        ),
        error = function(e) {
          warning("[", label, "] ", tag, " start ", i, " errored: ",
                  conditionMessage(e), call. = FALSE); NULL
        }
      )
      if (!is.null(res)) take(paste0(tag, "_start", i), res$x,
                              as.character(res$message), as.integer(res$termcd))
    }
  }

  ## 0. Coordinate descent over wages (solver coordinates; bracket widths are
  ## in those units). Each step zeros its log-labor residual,
  ## or minimizes its absolute value when no sign-change bracket exists.
  ## Repeated sweeps use shrinking brackets before later fallback methods run.
  if (!cleared()) {
    cd_n_sweeps <- as.integer(solver_value(config,
      "counterfactual_coord_descent_sweeps", 14L))
    cd_widths   <- solver_value(config,
      "counterfactual_coord_descent_widths",
      c(2.0, 1.0, 0.5, 0.25, 0.12, 0.06, 0.03, 0.015,
        0.008, 0.004, 0.002, 0.001, 0.0005, 0.00025))
    if (length(cd_widths) < cd_n_sweeps) {
      cd_widths <- rep_len(cd_widths, cd_n_sweeps)
    }
    base::message(sprintf(
      "  [%s] === coord_descent phase (n_sweeps=%d, shrinking brackets) ===",
      if (is.null(label)) "fallback" else label, cd_n_sweeps
    ))
    cur <- coords$to_x(best_result$par)
    for (sweep_idx in seq_len(cd_n_sweeps)) {
      if (cleared()) break
      hw_k <- cd_widths[sweep_idx]
      moved <- FALSE
      for (i in seq_along(cur)) {
        if (cleared()) break
        ri <- function(z) {
          x <- cur; x[i] <- z; fn_x_root(x)[i]
        }
        lo <- cur[i] - hw_k; hi <- cur[i] + hw_k
        f_lo <- tryCatch(ri(lo), error = function(e) NA_real_)
        f_hi <- tryCatch(ri(hi), error = function(e) NA_real_)
        if (!is.finite(f_lo) || !is.finite(f_hi)) next
        if (sign(f_lo) == sign(f_hi)) {
          opt_i <- tryCatch(
            stats::optimize(function(z) abs(ri(z)),
                            lower = lo, upper = hi, tol = 1e-10),
            error = function(e) NULL
          )
          if (!is.null(opt_i)) {
            new_cur <- cur; new_cur[i] <- opt_i$minimum
            take(sprintf("coord_descent_sweep%d_i%d_optim_hw%g",
                         sweep_idx, i, hw_k),
                 new_cur, "coord_descent_optim", NA_integer_)
            if (abs(ri(opt_i$minimum)) < abs(ri(cur[i]))) {
              cur[i] <- opt_i$minimum
              moved <- TRUE
            }
          }
          next
        }
        sol <- tryCatch(
          stats::uniroot(ri, lower = lo, upper = hi,
                         tol = 1e-12, maxiter = 300),
          error = function(e) NULL
        )
        if (is.null(sol)) next
        new_cur <- cur; new_cur[i] <- sol$root
        take(sprintf("coord_descent_sweep%d_i%d_uniroot_hw%g",
                     sweep_idx, i, hw_k),
             new_cur, "coord_descent_uniroot", NA_integer_)
        cur[i] <- sol$root
        moved <- TRUE
      }
      if (!moved) break
    }
  }
  if (cleared()) { best_result$converged <- TRUE; best_result$target_tol <- target_tol; return(best_result) }

  ## Apply the configured acceptance metric after coordinate descent. Continue
  ## when neither strict nor labor-weighted clearing holds.
  if (counterfactual_is_cleared(best_result, target_tol, config)) {
    best_result$converged <- TRUE; best_result$target_tol <- target_tol; return(best_result)
  }

  ## 1. nleqslv Broyden + dbldog (multistart)
  run_nleqslv("Broyden", "dbldog", "nleqslv_Broyden_dbldog")
  if (cleared()) { best_result$converged <- TRUE; best_result$target_tol <- target_tol; return(best_result) }

  ## 2. nleqslv Newton + dbldog (multistart)
  run_nleqslv("Newton",  "dbldog", "nleqslv_Newton_dbldog")
  if (cleared()) { best_result$converged <- TRUE; best_result$target_tol <- target_tol; return(best_result) }

  ## 3. nleqslv Broyden + qline (alternative globalization)
  run_nleqslv("Broyden", "qline",  "nleqslv_Broyden_qline")
  if (cleared()) { best_result$converged <- TRUE; best_result$target_tol <- target_tol; return(best_result) }

  ## 3.5. minpack.lm::nls.lm — Levenberg-Marquardt with QR damping. Distinct
  ## from nleqslv Broyden (which updates a quasi-Jacobian via secant) and from
  ## nleqslv Newton/dbldog (which uses an explicit Jacobian with dogleg
  ## globalization): nls.lm uses an explicit Jacobian with Marquardt damping,
  ## which controls the trust-region step size differently and is more robust
  ## near ill-conditioned regions. Runs from the running best across a small
  ## sweep of damping factors. Gated on the minpack.lm package being present;
  ## skipped silently otherwise.
  if (!cleared() && requireNamespace("minpack.lm", quietly = TRUE)) {
    base::message(sprintf(
      "  [%s] === minpack.lm::nls.lm phase (4 damping factors) ===",
      if (is.null(label)) "fallback" else label
    ))
    for (factor_val in c(100, 10, 1, 0.1)) {
      if (cleared()) break
      center_x <- coords$to_x(best_result$par)
      res <- tryCatch(
        minpack.lm::nls.lm(
          par = center_x, fn = fn_x_root,
          control = minpack.lm::nls.lm.control(
            maxiter = 500, factor = factor_val,
            ftol = 1e-12, ptol = 1e-12)),
        error = function(e) {
          warning("[", label, "] minpack_lm factor=", factor_val, " errored: ",
                  conditionMessage(e), call. = FALSE); NULL
        })
      if (!is.null(res)) {
        take(sprintf("minpack_lm_factor%g", factor_val),
             as.numeric(res$par),
             as.character(res$message), NA_integer_)
      }
    }
    if (cleared()) { best_result$converged <- TRUE; best_result$target_tol <- target_tol; return(best_result) }
  }

  ## 4. L-BFGS-B on SSR — multistart from running best + perturbations
  base::message(sprintf(
    "  [%s] === L-BFGS-B SSR phase (multistart=%d, includes running best) ===",
    if (is.null(label)) "fallback" else label,
    length(current_starts())
  ))
  starts <- current_starts()
  for (i in seq_along(starts)) {
    if (cleared()) break
    res <- tryCatch(
      stats::optim(starts[[i]], ssr_x, method = "L-BFGS-B",
                   control = list(maxit = 5000, factr = 1e7)),
      error = function(e) {
        warning("[", label, "] L-BFGS-B SSR start ", i, " errored: ",
                conditionMessage(e), call. = FALSE); NULL
      }
    )
    if (!is.null(res)) take(paste0("LBFGSB_SSR_start", i), res$par,
                            as.character(res$message), as.integer(res$convergence))
  }
  if (cleared()) { best_result$converged <- TRUE; best_result$target_tol <- target_tol; return(best_result) }

  ## 5. Nelder-Mead on SSR — multistart from running best + perturbations
  base::message(sprintf(
    "  [%s] === Nelder-Mead SSR phase (multistart=%d, includes running best) ===",
    if (is.null(label)) "fallback" else label,
    length(current_starts())
  ))
  starts <- current_starts()
  for (i in seq_along(starts)) {
    if (cleared()) break
    res <- tryCatch(
      stats::optim(starts[[i]], ssr_x, method = "Nelder-Mead",
                   control = list(maxit = 20000, reltol = 1e-14)),
      error = function(e) {
        warning("[", label, "] NM SSR start ", i, " errored: ",
                conditionMessage(e), call. = FALSE); NULL
      }
    )
    if (!is.null(res)) take(paste0("NM_SSR_start", i), res$par,
                            as.character(res$message), as.integer(res$convergence))
  }
  if (cleared()) { best_result$converged <- TRUE; best_result$target_tol <- target_tol; return(best_result) }

  ## 6. LHS-dfsane wide-multistart search in solver coordinates, centered on the
  ## running best and followed by derivative-free spectral residual solves.
  if (!cleared() && requireNamespace("BB", quietly = TRUE)) {
    lhs_n         <- as.integer(solver_value(config, "counterfactual_lhs_dfsane_n_starts", 8L))
    lhs_halfwidth <- solver_value(config, "counterfactual_lhs_dfsane_halfwidth", 2.5)
    lhs_maxit     <- as.integer(solver_value(config, "counterfactual_lhs_dfsane_maxit", 600L))
    base::message(sprintf(
      "  [%s] === LHS-dfsane phase (n_starts=%d, halfwidth=%g uniform solver coords) ===",
      if (is.null(label)) "fallback" else label, lhs_n, lhs_halfwidth
    ))
    set.seed(counterfactual_stable_seed(label, 17L))
    center_x <- coords$to_x(best_result$par)
    for (i in seq_len(lhs_n)) {
      if (cleared()) break
      perturb <- stats::runif(length(center_x), -lhs_halfwidth, lhs_halfwidth)
      s_par_x <- center_x + perturb
      res <- tryCatch(
        BB::dfsane(par = s_par_x, fn = fn_x_root, method = 2,
                   control = list(maxit = lhs_maxit, tol = 1e-6, M = 10,
                                  noimp = 100, trace = FALSE)),
        error = function(e) {
          warning("[", label, "] LHS_dfsane start ", i, " errored: ",
                  conditionMessage(e), call. = FALSE); NULL
        })
      if (!is.null(res)) {
        take(paste0("LHS_dfsane_start", i),
             as.numeric(res$par),
             as.character(res$message), NA_integer_)
      }
    }
    if (cleared()) {
      best_result$converged <- TRUE
      best_result$target_tol <- target_tol
      return(best_result)
    }
  }

  ## 7. PSO global search on SSR using the in-house `pso_solve` from
  ## structural_solver.R (no external pso package dependency). Box is centered
  ## on the current best (solver coordinates) with a configurable half-width. Last-
  ## resort because each fn eval calls solve_wages for every firm in the
  ## market.
  halfwidth   <- solver_value(config, "counterfactual_fallback_pso_halfwidth", 3)
  n_particles <- as.integer(solver_value(config, "counterfactual_fallback_pso_particles", 40L))
  n_iter      <- as.integer(solver_value(config, "counterfactual_fallback_pso_iter", 100L))
  pso_w       <- solver_value(config, "pso_w", 0.7)
  pso_c1      <- solver_value(config, "pso_c1", 1.5)
  pso_c2      <- solver_value(config, "pso_c2", 1.5)
  ## Always trace PSO gbest progress in fallback context (every 10 iters)
  pso_trace   <- 1L
  center      <- coords$to_x(best_result$par)
  set.seed(counterfactual_stable_seed(label, 31L))
  base::message(sprintf(
    "  [%s] === PSO SSR phase (particles=%d, iters=%d, halfwidth=%g around running best) ===",
    if (is.null(label)) "fallback" else label,
    n_particles, n_iter, halfwidth
  ))
  res <- tryCatch(
    pso_solve(
      fn = ssr_x,
      lower = center - halfwidth,
      upper = center + halfwidth,
      seed_particle = center,
      n_particles = n_particles, n_iter = n_iter,
      w = pso_w, c1 = pso_c1, c2 = pso_c2,
      trace = pso_trace,
      label = if (is.null(label)) "fallback" else label
    ),
    error = function(e) {
      warning("[", label, "] PSO SSR errored: ",
              conditionMessage(e), call. = FALSE); NULL
    }
  )
  if (!is.null(res)) take("PSO_SSR", res$par,
                          paste("pso_solve ssq=", signif(res$value, 6)),
                          NA_integer_)

  ## 8. (coord_descent moved to phase 0 -- see top of ladder.)

  best_result$converged <- counterfactual_is_cleared(best_result, target_tol, config)
  best_result$target_tol <- target_tol
  best_result
}

counterfactual_store_wage_solution <- function(wage_table, result, cnty, qy,
                                               solution_type = NULL,
                                               config = CONFIG) {
  wage_cols <- paste0("w", seq_len(config$n_worker_types))
  residual_cols <- paste0("resid_", seq_len(config$n_worker_types))
  selector <- wage_table$county == cnty & wage_table$quarter_year == qy
  if (!is.null(solution_type)) {
    selector <- selector & wage_table$sol_type == solution_type
  }
  rows <- which(selector)

  for (idx in seq_along(wage_cols)) {
    data.table::set(wage_table, rows, wage_cols[idx], result$par[idx])
  }
  data.table::set(wage_table, rows, "fval", result$residual)
  data.table::set(wage_table, rows, "converged", result$converged)
  data.table::set(wage_table, rows, "method", result$method)
  data.table::set(wage_table, rows, "termcd", result$termcd)
  msg <- result$message
  if (is.null(msg) || length(msg) == 0L) msg <- NA_character_
  data.table::set(wage_table, rows, "message", msg)
  data.table::set(wage_table, rows, "target_tol", result$target_tol)
  for (idx in seq_along(residual_cols)) {
    data.table::set(
      wage_table,
      rows,
      residual_cols[idx],
      result$residual_components[idx]
    )
  }

  invisible(wage_table)
}
