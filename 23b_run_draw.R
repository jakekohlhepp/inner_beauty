#' =============================================================================
#' STEP 23b: Run One Parameter Draw Through the Counterfactual Pipeline
#' =============================================================================
#' Usage (from the project root):
#'   Rscript 23b_run_draw.R <draw_id> [variant]
#'     draw_id  0 = point estimate; 1..N = row of 23_parameter_draws.rds.
#'              Under a Slurm array, "array" reads SLURM_ARRAY_TASK_ID.
#'     variant  "draw" (default), or "fe_only": the point estimate with only
#'              the 33 county x quarter demand intercepts replaced by draw
#'              <draw_id>'s (check that those intercepts have no effect).
#'
#' For each draw the script builds a private folder under JMP_DRAW_ROOT that
#' symlinks the code, utils/, mkdata/ and renv/ and has its own results/ and
#' analysis_final/ folders (project_path() resolves the root from the working
#' directory, so the numbered scripts run unmodified). It writes the drawn
#' 06_parameters.rds there, then runs
#'   09 -> 12 -> 13 -> 14, 15, 16, 17 -> 18
#' with the parameter-draw flags:
#'   JMP_CF_FOCUS_ONLY=true    09 keeps only the focus quarter
#'   JMP_DATA_ONLY=true        09/12 skip figures; 18 saves unrounded numbers
#'   JMP_CF13_SOLVER=nleqslv   13 uses the 14-17 wage solver
#'   JMP_CF13_SOLVE_FIXEDPOINT_MAX_ITER, JMP_CF13_RESID_CORES  13 speed-ups
#'   JMP_CF13_SOLVE_TIME_LIMIT_MIN=180  each county's baseline solve stops
#'                             after 3 hours
#'   JMP_IMM_TARGET_OVERRIDE   immigration target fixed at the point estimate's
#' Any of these already set in the environment are left as they are.
#'
#' County mode (JMP_DRAW_COUNTY=<fips>, used for all draws): the run covers one
#' county. The private folder gets a config.R that sources the project's and
#' keeps only that county in CONFIG$counties, so the numbered scripts solve
#' that county alone (the counties are separate markets with separate
#' parameters). Label d0001_c17031; reference d0000_c17031.rds. Unset or "all":
#' the three counties together (used for the checks).
#'
#' Rejection rule (county mode, draws >= 1; see
#' docs/parameter_draw_counterfactuals.md): there is no pre-screen. A
#' county-draw is rejected ("rejected_baseline") when 13's baseline equilibrium
#' has not cleared by the time the solve stops, either at the 3-hour limit or
#' earlier because every solver method was exhausted, or when 13 as a whole
#' (residual adjustment + solve) has not finished within 6 hours
#' (JMP_DRAW_13_TIME_LIMIT_MIN=360, county mode only; 23b stops 13 with GNU
#' timeout); 14-18 are then skipped. result$reject_reason records which.
#' Rejections are recorded in the result file and counted by 23c.
#'
#' Crashes: a step killed by a signal (exit status above 128, e.g. 139 for the
#' segfaults seen in forked solves) is rerun once from the same inputs; a second
#' crash ends the county-draw as "crashed_<step>", a category of its own (not a
#' rejection). R errors (exit 1) are not rerun: a rerun would repeat them.
#' Check hook: JMP_DRAW_TEST_CRASH=13:1[,13:2] makes those attempts of a step
#' segfault on purpose.
#'
#' A counterfactual cell (county x Reallocation/Reorganization) that does not
#' clear is retried once from a warm start: this draw's baseline wages plus the
#' point-estimate counterfactual's wage change. The better of the two attempts
#' is kept per cell. Requires the point-estimate result (JMP_DRAW_REFERENCE,
#' default <root>/results/d0000[_c<county>].rds).
#'
#' Output: <root>/results/<label>.rds (compact: inputs, step status/timings,
#' diagnostics, all equilibrium wages, and the unrounded 18 table numbers).
#' The private folder is deleted afterwards unless JMP_DRAW_KEEP=true; logs are
#' kept under <root>/logs/<label>/ when anything failed or did not clear.
#'
#' Env: JMP_DRAW_ROOT (required), JMP_DRAW_COUNTY, JMP_DRAW_KEEP, JMP_DRAW_FORCE,
#'      JMP_DRAW_REFERENCE, JMP_DRAW_CF_PARALLEL (CF scripts run at once, default 1)
#'
#' Do not edit the project's .R files while draws are running: Rscript reads a
#' script as it executes it, so an edit breaks running jobs.
#' =============================================================================

suppressPackageStartupMessages(library("data.table"))
source("config.R")

flag_on <- function(name) {
  tolower(Sys.getenv(name, unset = "false")) %in% c("true", "1", "yes")
}
set_default_env <- function(name, value) {
  if (!nzchar(Sys.getenv(name))) do.call(Sys.setenv, setNames(list(value), name))
  Sys.getenv(name)
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L)
draw_id <- if (identical(args[1], "array")) {
  as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
} else {
  as.integer(args[1])
}
variant <- if (length(args) >= 2L) args[2] else "draw"
stopifnot(is.finite(draw_id), draw_id >= 0L, variant %in% c("draw", "fe_only"))
if (identical(variant, "fe_only")) stopifnot(draw_id >= 1L)

project_root <- get_project_root()
draw_root <- Sys.getenv("JMP_DRAW_ROOT")
stopifnot(nzchar(draw_root))
draw_root <- normalizePath(draw_root, mustWork = FALSE)
draw_county <- Sys.getenv("JMP_DRAW_COUNTY", unset = "all")
if (!nzchar(draw_county)) draw_county <- "all"
county_mode <- !identical(draw_county, "all")
if (county_mode) stopifnot(draw_county %in% CONFIG$counties)
county_suffix <- if (county_mode) paste0("_c", draw_county) else ""
label <- sprintf("d%04d%s%s", draw_id, if (identical(variant, "fe_only")) "_fe" else "",
                 county_suffix)
result_path <- file.path(draw_root, "results", paste0(label, ".rds"))
draw_dir <- file.path(draw_root, "work", label)
log_keep_dir <- file.path(draw_root, "logs", label)
dir.create(dirname(result_path), recursive = TRUE, showWarnings = FALSE)

if (file.exists(result_path) && !flag_on("JMP_DRAW_FORCE")) {
  message("[23b] ", label, ": result exists (", result_path, "); skipping.")
  quit(save = "no", status = 0)
}

## ---------------------------------------------------------------------------
## Parameter vector for this run.
## ---------------------------------------------------------------------------
draws <- readRDS(file.path(project_root, "results", "data", "23_parameter_draws.rds"))
params <- as.data.table(readRDS(file.path(project_root, "results", "data", "06_parameters.rds")))
stopifnot(identical(params$parm_name, names(draws$theta_hat)),
          max(abs(params$coefficients - draws$theta_hat)) == 0)
theta <- draws$theta_hat
if (draw_id >= 1L) {
  stopifnot(draw_id <= nrow(draws$draws))
  if (identical(variant, "fe_only")) {
    theta[draws$index$fe] <- draws$draws[draw_id, draws$index$fe]
  } else {
    theta <- draws$draws[draw_id, ]
  }
}
stopifnot(identical(names(theta), params$parm_name), all(is.finite(theta)))

## ---------------------------------------------------------------------------
## Reference (point-estimate) result: immigration targets and warm starts.
## ---------------------------------------------------------------------------
reference_path <- set_default_env("JMP_DRAW_REFERENCE",
                                  file.path(draw_root, "results",
                                            paste0("d0000", county_suffix, ".rds")))
reference <- if (draw_id >= 1L && file.exists(reference_path)) readRDS(reference_path) else NULL
if (draw_id >= 1L && is.null(reference)) {
  stop("[23b] draws >= 1 need the point-estimate result at ", reference_path,
       " (run draw 0 first): it fixes the immigration targets and seeds retries.")
}
if (!is.null(reference)) {
  stopifnot(identical(reference$status, "ok"))
  set_default_env("JMP_IMM_TARGET_OVERRIDE",
                  paste(names(reference$imm_targets), reference$imm_targets,
                        sep = "=", collapse = ","))
}

## 16 and 18 require every county named in the override to be solved, so in
## county mode keep only this county's entry.
if (county_mode && nzchar(Sys.getenv("JMP_IMM_TARGET_OVERRIDE"))) {
  kv <- trimws(strsplit(Sys.getenv("JMP_IMM_TARGET_OVERRIDE"), ",")[[1]])
  Sys.setenv(JMP_IMM_TARGET_OVERRIDE = paste(kv[sub("=.*$", "", kv) == draw_county],
                                             collapse = ","))
}

## Parameter-draw flags (callers may override any of them).
set_default_env("JMP_CF_FOCUS_ONLY", "true")
set_default_env("JMP_DATA_ONLY", "true")
set_default_env("JMP_CF13_SOLVER", "nleqslv")
## 09's gamma bisection keeps the production bracket [1, 10000]: bisection()
## already expands it (upper end without limit, lower end down to ~0.005), and
## any other bracket changes the midpoint sequence and so the roots within
## outertol (a 1e-3..1e7 bracket moved d0000's wages by ~1e-4 and flipped
## 18-table digits). JMP_GAMMA_BRACKET_MIN/MAX remain available as overrides.
## Iteration cap for the BBsolve tier (production default 10000). In draw mode
## BBsolve is only a fallback after nleqslv; the cap bounds a failing solve.
set_default_env("JMP_COUNTERFACTUAL_BBSOLVE_MAXIT", "1000")
total_cpus <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1")))
## 13's baseline solve: assignment fixed point capped at 1e5 SQUAREM iterations
## during the search, then polished at the production cap (5e6). At theta-hat,
## at the parameter wages one evaluation costs ~507 s (NY) / ~3600 s (LA)
## uncapped and ~17 s / ~27 s at 1e5; at the equilibrium wages every salon
## converges within 2,713 iterations, so the polish is cheap and exact.
## The residual adjustment keeps the
## production cap: capping it at 1e5 moves c_endog by up to 10.5 in LA.
set_default_env("JMP_CF13_SOLVE_FIXEDPOINT_MAX_ITER", "100000")
set_default_env("JMP_CF13_RESID_CORES", as.character(total_cpus))
## Unsolvable draws: each county's baseline solve (capped stage + polish) stops
## after 3 hours, and a county-draw whose baseline has not cleared is rejected
## Successful pilot solves took at most ~15
## minutes; failing ones ran 3-9 hours without clearing.
set_default_env("JMP_CF13_SOLVE_TIME_LIMIT_MIN", "180")
## The 3-hour limit starts after 13's residual adjustment, which can itself run
## for hours on some draws (NY d0961, rho closest to 0: over 3.5 hours). 13 as a
## whole is therefore stopped after 6 hours and the county-draw rejected (user
## decision 2026-11-19), so every county-draw ends with a recorded outcome
## instead of being killed at the Slurm wall time. County mode only.
limit_13_min <- if (county_mode) {
  as.numeric(set_default_env("JMP_DRAW_13_TIME_LIMIT_MIN", "360"))
} else NA_real_
stopifnot(is.na(limit_13_min) || limit_13_min > 0)
cf_parallel <- max(1L, as.integer(Sys.getenv("JMP_DRAW_CF_PARALLEL", unset = "1")))
flag_names <- c("JMP_DRAW_COUNTY", "JMP_CF_FOCUS_ONLY", "JMP_DATA_ONLY", "JMP_CF13_SOLVER",
                "JMP_GAMMA_BRACKET_MIN", "JMP_GAMMA_BRACKET_MAX",
                "JMP_CF13_SOLVE_FIXEDPOINT_MAX_ITER", "JMP_CF13_RESID_CORES",
                "JMP_CF13_SOLVE_TIME_LIMIT_MIN", "JMP_DRAW_13_TIME_LIMIT_MIN",
                "JMP_DRAW_TEST_CRASH",
                "JMP_COUNTERFACTUAL_FIXEDPOINT_MAX_ITER",
                "JMP_IMM_TARGET_OVERRIDE", "JMP_COUNTERFACTUAL_BBSOLVE_MAXIT",
                "JMP_COUNTERFACTUAL_FALLBACK_PSO_ITER",
                "JMP_COUNTERFACTUAL_FALLBACK_PSO_PARTICLES", "JMP_COUNTERFACTUAL_WAGE_TOL")
flags_used <- vapply(flag_names, Sys.getenv, character(1))

## ---------------------------------------------------------------------------
## Private run folder.
## ---------------------------------------------------------------------------
if (dir.exists(draw_dir)) unlink(draw_dir, recursive = TRUE)
for (d in c("results/data/counterfactuals", "results/out/tables", "results/out/figures",
            "analysis_final/data", "analysis_final/out/tables",
            "analysis_final/out/figures", "logs")) {
  dir.create(file.path(draw_dir, d), recursive = TRUE, showWarnings = FALSE)
}
link_names <- c(list.files(project_root, pattern = "\\.R$"),
                ".Rprofile", "refactor_estimation.Rproj", "renv.lock",
                "utils", "mkdata", "renv")
for (nm in link_names) {
  src <- file.path(project_root, nm)
  if (file.exists(src)) file.symlink(src, file.path(draw_dir, nm))
}
## County mode: 09 runs on all three counties (its data checks assert facts
## about the full panel, e.g. exactly one 2021.2 avg_labor outlier, which is in
## Los Angeles), then its output is cut to the county and this config.R, which
## sources the project's and keeps one county, replaces the symlink for 12-18.
## counties and counties_padded are parallel vectors.
write_county_config <- function() {
  unlink(file.path(draw_dir, "config.R"))
  writeLines(c(
    "## Written by 23b_run_draw.R (county mode): the project's config, one county.",
    sprintf("source(%s, local = environment())", deparse(file.path(project_root, "config.R"))),
    sprintf(".jmp_draw_keep <- match(%s, CONFIG$counties)", deparse(draw_county)),
    "stopifnot(length(.jmp_draw_keep) == 1L, !is.na(.jmp_draw_keep))",
    "CONFIG$counties <- CONFIG$counties[.jmp_draw_keep]",
    "CONFIG$counties_padded <- CONFIG$counties_padded[.jmp_draw_keep]",
    "rm(.jmp_draw_keep)"
  ), file.path(draw_dir, "config.R"))
}
params_draw <- copy(params)
params_draw[, coefficients := unname(theta)]
saveRDS(params_draw, file.path(draw_dir, "results", "data", "06_parameters.rds"))
if (flag_on("JMP_DRAW_DRY_RUN")) {
  message("[23b] dry run: ", label, " folder ready at ", draw_dir, "; flags: ",
          paste(names(flags_used), flags_used, sep = "=", collapse = " "))
  quit(save = "no", status = 0)
}

cf_dir <- file.path(draw_dir, "results", "data", "counterfactuals")
cf_specs <- list(
  "14" = list(script = "14_counterfactual_diffusion.R", wages = "14_wages_diffusion.rds",
              prod = "14_prod_diffusion.rds", warm = "14_warm_start_wages_diffusion.rds"),
  "15" = list(script = "15_counterfactual_sales_tax.R", wages = "15_wages_salestax.rds",
              prod = "15_prod_salestax.rds", warm = "15_warm_start_wages_salestax.rds"),
  "16" = list(script = "16_counterfactual_immigration.R", wages = "16_wages_immigration.rds",
              prod = "16_prod_immigration.rds", warm = "16_warm_start_wages_immigration.rds"),
  "17" = list(script = "17_counterfactual_merger.R", wages = "17_wages_merger.rds",
              prod = "17_prod_merger.rds", warm = "17_warm_start_wages_merger.rds")
)

## Runs one numbered script; one row per attempt. outcome: "ok"; "error" (R
## error, exit 1-128); "crash" (killed by a signal, exit > 128); "time_limit"
## (stopped at limit_min). A crash is rerun once (the first attempt's log is
## kept as <tag>_crash1.log). With limit_min the script runs under GNU timeout,
## which signals its whole process group, forked solver children included
## (SIGTERM, then SIGKILL 2 minutes later); timeout exits 124 (or 137 after the
## SIGKILL) once the limit has passed. The command runs as
## sh -c '<cmd>; exit $?' so a signal death always comes back as 128 + signal
## (R's system2 would otherwise return the raw wait status, which for a child
## of timeout is 11, not 139); core dumps are off. Exit codes checked on a
## compute node (2026-11-19): segfault 139 with and without timeout, R error 1,
## limit 124, no forked child left behind.
test_crash <- trimws(strsplit(Sys.getenv("JMP_DRAW_TEST_CRASH"), ",")[[1]])
run_step <- function(script, log_tag, cpus, limit_min = NA_real_) {
  out <- data.table()
  for (attempt in 1:2) {
    log_file <- file.path(draw_dir, "logs", paste0(log_tag, ".log"))
    run_script <- script
    if (paste0(log_tag, ":", attempt) %in% test_crash) {
      run_script <- "jmp_test_crash.R"
      writeLines("tools::pskill(Sys.getpid(), 11L)  # SIGSEGV", file.path(draw_dir, run_script))
    }
    inner <- paste("Rscript", run_script)
    if (is.finite(limit_min)) {
      inner <- paste("timeout --signal=TERM --kill-after=120",
                     sprintf("%ds", ceiling(60 * limit_min)), inner)
    }
    t0 <- Sys.time()
    status <- as.integer(system2("sh", c("-c", shQuote(paste("ulimit -c 0;", inner, "; exit $?"))),
                                 stdout = log_file, stderr = log_file,
                                 env = paste0("SLURM_CPUS_PER_TASK=", cpus)))
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    outcome <- if (status == 0L) {
      "ok"
    } else if (is.finite(limit_min) && status %in% c(124L, 137L) && secs >= 60 * limit_min - 5) {
      "time_limit"
    } else if (status > 128L) {
      "crash"
    } else {
      "error"
    }
    message(sprintf("[23b] %s %s: exit %d (%s), %.1f min", label, log_tag, status, outcome, secs / 60))
    out <- rbind(out, data.table(step = log_tag, attempt = attempt, status = status,
                                 outcome = outcome, secs = secs))
    if (!identical(outcome, "crash") || attempt == 2L) break
    file.rename(log_file, file.path(draw_dir, "logs", paste0(log_tag, "_crash1.log")))
    message("[23b] ", label, " ", log_tag, ": crashed; rerunning once.")
  }
  out
}
## The final attempt of each step.
last_attempts <- function(s) s[s[, .I[.N], by = step]$V1]

wage_cols <- paste0("w", seq_len(CONFIG$n_worker_types))
focus_qy <- if (length(CONFIG$counterfactual_focus_quarters) > 0) {
  CONFIG$counterfactual_focus_quarters[[1]]
} else {
  max(CONFIG$estimation_quarters)
}
read_cells <- function(path) {
  if (!file.exists(path)) return(NULL)
  w <- as.data.table(readRDS(path))
  w <- w[quarter_year == focus_qy]
  w[, county := as.character(county)]
  if ("sol_type" %in% names(w)) w[, sol_type := as.character(sol_type)]
  w
}
setwd(draw_dir)
steps <- data.table()
status <- "ok"
t_start <- Sys.time()

## Focus-quarter gammas, one row per salon.
read_gamma_salon <- function() {
  p <- file.path("results", "data", "09_withgammas.rds")
  if (!file.exists(p)) return(NULL)
  g <- as.data.table(readRDS(p))[quarter_year == focus_qy]
  g[, county := as.character(county)]
  g <- unique(g[, .(county, location_id, s_index, s_bound, gamma_invert)])
  if (anyDuplicated(g[, .(county, location_id)])) {
    warning("[23b] 09_withgammas has several focus-quarter rows for some salons.", call. = FALSE)
  }
  g
}

## 09 -> 12 -> 13: each must succeed. The focus-quarter gammas are kept as a
## diagnostic only (no screen).
gamma_salon <- NULL
reject_reason <- NA_character_
for (st in list(c("09_invert_gammas.R", "09"), c("12_validate.R", "12"),
                c("13_counterfactual_prep.R", "13"))) {
  steps <- rbind(steps, run_step(st[1], st[2], total_cpus,
                                 if (identical(st[2], "13")) limit_13_min else NA_real_))
  last <- tail(steps, 1)
  if (identical(last$outcome, "time_limit")) {
    status <- "rejected_baseline"
    reject_reason <- "13_time_limit"
    message("[23b] ", label, ": 13 stopped at the ", limit_13_min,
            "-minute limit; 14-18 skipped.")
    break
  }
  if (identical(last$outcome, "crash")) {
    status <- paste0("crashed_", st[2])
    break
  }
  if (last$status != 0L) {
    status <- paste0("failed_", st[2])
    break
  }
  if (identical(st[2], "09")) {
    if (county_mode) {
      g_path_09 <- file.path("results", "data", "09_withgammas.rds")
      g09 <- readRDS(g_path_09)
      g09 <- g09[as.character(g09$county) == draw_county, ]
      stopifnot(nrow(g09) > 0L)
      saveRDS(g09, g_path_09)
      write_county_config()
    }
    gamma_salon <- read_gamma_salon()
  }
}

baseline <- NULL
cf_pass1 <- list()
cf_final <- list()
retried <- data.table()
if (identical(status, "ok")) {
  baseline <- read_cells(file.path(cf_dir, "13_initial_wages.rds"))
  if (county_mode && draw_id >= 1L &&
      !(nrow(baseline) == 1L && all(baseline$converged %in% TRUE & is.finite(baseline$fval)))) {
    status <- "rejected_baseline"
    reject_reason <- if (any(baseline$method %in% "time_limit")) "solve_time_limit" else "not_cleared"
    message("[23b] ", label, ": baseline did not clear (method ",
            paste(baseline$method, collapse = ","), ", max|r| ",
            paste(signif(baseline$fval, 3), collapse = ","), "); 14-18 skipped.")
  }
}
if (identical(status, "ok")) {

  ## 14-17, optionally several at once.
  cf_keys <- names(cf_specs)
  cf_cpus <- max(1L, total_cpus %/% min(cf_parallel, length(cf_keys)))
  run_cf <- function(k) run_step(cf_specs[[k]]$script, k, cf_cpus)
  cf_steps <- if (cf_parallel > 1L) {
    parallel::mclapply(cf_keys, run_cf, mc.cores = cf_parallel, mc.preschedule = FALSE)
  } else {
    lapply(cf_keys, run_cf)
  }
  steps <- rbind(steps, rbindlist(cf_steps))

  for (k in cf_keys) {
    cf_pass1[[k]] <- read_cells(file.path(cf_dir, cf_specs[[k]]$wages))
  }

  ## Retry cells that did not clear, from shifted point-estimate warm starts.
  for (k in cf_keys) {
    w1 <- cf_pass1[[k]]
    if (is.null(w1) || is.null(reference) || is.null(reference$cf_final[[k]])) next
    bad <- w1[!(converged %in% TRUE & is.finite(fval))]
    if (nrow(bad) == 0L) next
    ref_base <- reference$baseline
    ref_cf <- reference$cf_final[[k]]
    warm <- copy(w1[, c("county", "quarter_year", "sol_type", wage_cols), with = FALSE])
    for (i in seq_len(nrow(warm))) {
      cn <- warm$county[i]; stp <- warm$sol_type[i]
      b_draw <- as.numeric(baseline[county == cn, ..wage_cols])
      b_ref <- as.numeric(ref_base[county == cn, ..wage_cols])
      c_ref <- as.numeric(ref_cf[county == cn & sol_type == stp, ..wage_cols])
      if (length(b_draw) == 5L && length(b_ref) == 5L && length(c_ref) == 5L) {
        set(warm, i, wage_cols, as.list(b_draw + (c_ref - b_ref)))
      }
    }
    saveRDS(warm, file.path(cf_dir, cf_specs[[k]]$warm))
    file.copy(file.path(cf_dir, cf_specs[[k]]$wages),
              file.path(cf_dir, sub("\\.rds$", "_pass1.rds", cf_specs[[k]]$wages)), overwrite = TRUE)
    file.copy(file.path(cf_dir, cf_specs[[k]]$prod),
              file.path(cf_dir, sub("\\.rds$", "_pass1.rds", cf_specs[[k]]$prod)), overwrite = TRUE)
    steps <- rbind(steps, run_step(cf_specs[[k]]$script, paste0(k, "_retry"), total_cpus))
    unlink(file.path(cf_dir, cf_specs[[k]]$warm))

    ## Per cell, keep the better attempt (cleared beats not; then lower fval).
    w_raw1 <- as.data.table(readRDS(file.path(cf_dir, sub("\\.rds$", "_pass1.rds", cf_specs[[k]]$wages))))
    p_raw1 <- readRDS(file.path(cf_dir, sub("\\.rds$", "_pass1.rds", cf_specs[[k]]$prod)))
    if (!file.exists(file.path(cf_dir, cf_specs[[k]]$wages))) next
    w_raw2 <- as.data.table(readRDS(file.path(cf_dir, cf_specs[[k]]$wages)))
    p_raw2 <- readRDS(file.path(cf_dir, cf_specs[[k]]$prod))
    w_out <- copy(w_raw1)
    p_keep <- rep(TRUE, nrow(p_raw1))
    p_add <- list()
    for (i in seq_len(nrow(bad))) {
      cn <- bad$county[i]; stp <- bad$sol_type[i]
      r1 <- which(as.character(w_raw1$county) == cn & w_raw1$quarter_year == focus_qy &
                    as.character(w_raw1$sol_type) == stp)
      r2 <- which(as.character(w_raw2$county) == cn & w_raw2$quarter_year == focus_qy &
                    as.character(w_raw2$sol_type) == stp)
      if (length(r1) != 1L || length(r2) != 1L) next
      better <- (isTRUE(w_raw2$converged[r2]) && !isTRUE(w_raw1$converged[r1])) ||
        (isTRUE(w_raw2$converged[r2]) == isTRUE(w_raw1$converged[r1]) &&
           is.finite(w_raw2$fval[r2]) && w_raw2$fval[r2] < w_raw1$fval[r1])
      retried <- rbind(retried, data.table(cf = k, county = cn, sol_type = stp,
                                           fval_pass1 = w_raw1$fval[r1],
                                           fval_retry = w_raw2$fval[r2],
                                           converged_retry = isTRUE(w_raw2$converged[r2]),
                                           used_retry = better))
      if (better) {
        r_out <- which(as.character(w_out$county) == cn & w_out$quarter_year == focus_qy &
                         as.character(w_out$sol_type) == stp)
        w_out <- rbind(w_out[-r_out], w_raw2[r2])
        ## prod panels carry duplicated county/quarter_year columns from the
        ## outer data.table() wrapper; the first copies are the cell keys.
        p_keep <- p_keep & !(as.character(p_raw1[[1]]) == cn & as.character(p_raw1$sol_type) == stp)
        p_add[[length(p_add) + 1L]] <- p_raw2[as.character(p_raw2[[1]]) == cn &
                                                as.character(p_raw2$sol_type) == stp]
      }
    }
    p_out <- rbindlist(c(list(p_raw1[p_keep]), p_add), use.names = FALSE)
    saveRDS(w_out, file.path(cf_dir, cf_specs[[k]]$wages))
    saveRDS(p_out, file.path(cf_dir, cf_specs[[k]]$prod))
  }

  for (k in cf_keys) cf_final[[k]] <- read_cells(file.path(cf_dir, cf_specs[[k]]$wages))

  cf_last <- last_attempts(steps)[step %in% cf_keys]
  if (all(cf_last$status == 0L) &&
      all(vapply(cf_specs, function(s) file.exists(file.path(cf_dir, s$wages)), logical(1)))) {
    steps <- rbind(steps, run_step("18_counterfactual_summary.R", "18", 1L))
    last <- tail(steps, 1)
    if (identical(last$outcome, "crash")) {
      status <- "crashed_18"
    } else if (last$status != 0L) {
      status <- "failed_18"
    }
  } else if (any(cf_last$outcome == "crash")) {
    status <- paste0("crashed_", cf_last[outcome == "crash"]$step[1])
  } else {
    status <- "failed_cf"
  }
}

## ---------------------------------------------------------------------------
## Collect the compact result.
## ---------------------------------------------------------------------------
gamma_diag <- NULL
g_path <- file.path(draw_dir, "results", "data", "09_withgammas.rds")
if (file.exists(g_path)) {
  g <- as.data.table(readRDS(g_path))
  gmin <- as.numeric(Sys.getenv("JMP_GAMMA_BRACKET_MIN"))
  gmax <- as.numeric(Sys.getenv("JMP_GAMMA_BRACKET_MAX"))
  gamma_diag <- g[, .(
    n = .N, n_inf = sum(is.infinite(gamma_invert)), n_zero = sum(gamma_invert == 0),
    min_pos = suppressWarnings(min(gamma_invert[is.finite(gamma_invert) & gamma_invert > 0])),
    max_finite = suppressWarnings(max(gamma_invert[is.finite(gamma_invert)])),
    n_near_bracket = sum(is.finite(gamma_invert) & gamma_invert > 0 &
                           (gamma_invert < 1.01 * gmin | gamma_invert > 0.99 * gmax))
  ), by = county]
}
clipped_cost <- NULL
pi_path <- file.path(cf_dir, "13_prod_initial.rds")
if (file.exists(pi_path)) {
  pinit <- as.data.table(readRDS(pi_path))
  pinit <- pinit[, !duplicated(names(pinit)), with = FALSE]
  clipped_cost <- pinit[, .(n_firms = .N, n_cost_clipped = sum(C <= 0)), by = county]
}
imm_targets <- NULL
if (!is.null(baseline) && nrow(baseline) > 0L) {
  imm_targets <- setNames(apply(as.matrix(baseline[, ..wage_cols]), 1, which.min),
                          baseline$county)
  ov <- Sys.getenv("JMP_IMM_TARGET_OVERRIDE")
  imm_targets_own <- imm_targets
  if (nzchar(ov)) {
    for (kv in strsplit(ov, ",")[[1]]) {
      parts <- strsplit(trimws(kv), "=")[[1]]
      imm_targets[[parts[1]]] <- as.integer(parts[2])
    }
  }
} else {
  imm_targets_own <- NULL
}
numbers_path <- file.path(cf_dir, "18_summary_numbers.rds")
numbers <- if (file.exists(numbers_path)) readRDS(numbers_path) else NULL
if (identical(status, "ok") && is.null(numbers)) status <- "failed_18"
total_labor <- if (file.exists(file.path(cf_dir, "13_total_labor.rds"))) {
  as.data.table(readRDS(file.path(cf_dir, "13_total_labor.rds")))
} else NULL

result <- list(
  draw_id = draw_id, variant = variant, label = label, status = status,
  reject_reason = reject_reason, n_crashes = sum(steps$outcome %in% "crash"),
  county = draw_county, theta = theta, steps = steps,
  total_minutes = as.numeric(difftime(Sys.time(), t_start, units = "mins")),
  gamma = gamma_diag, gamma_salon = gamma_salon,
  cost_clipped = clipped_cost,
  baseline = baseline, total_labor = total_labor,
  imm_targets = imm_targets, imm_targets_own_argmin = imm_targets_own,
  cf_pass1 = cf_pass1, cf_final = cf_final, retried = retried,
  numbers = numbers, flags = flags_used,
  host = Sys.info()[["nodename"]], slurm_job = Sys.getenv("SLURM_JOB_ID"),
  created_at = Sys.time()
)
saveRDS(result, result_path)

any_unconverged <- (!is.null(baseline) && !all(baseline$converged %in% TRUE)) ||
  any(vapply(cf_final, function(w) !all(w$converged %in% TRUE), logical(1)))
if (!identical(status, "ok") || any_unconverged || any(steps$outcome %in% "crash")) {
  dir.create(log_keep_dir, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(file.path(draw_dir, "logs"), full.names = TRUE), log_keep_dir, overwrite = TRUE)
}
setwd(project_root)
if (!flag_on("JMP_DRAW_KEEP")) unlink(draw_dir, recursive = TRUE)
message(sprintf("[23b] %s: status %s, %.1f min, wrote %s", label, status,
                result$total_minutes, result_path))
## The point-estimate run is the reference for every draw: fail the job when it
## did not complete, so dependent Slurm jobs do not start. (Draw runs exit 0;
## their status is in the result file.)
if (draw_id == 0L && !identical(status, "ok")) quit(save = "no", status = 1)
