#' =============================================================================
#' STEP 23c: Summarize Counterfactual Uncertainty Across Parameter Draws
#' =============================================================================
#' Reads the per-county draw results written by 23b_run_draw.R (county mode)
#' and reports, for every entry of the two 18 tables, the point estimate
#' (d0000_c<county> = theta_hat, run through the same code) and percentile
#' intervals across the usable parameter draws.
#'
#' The unit of rejection is a county-draw (the counties are separate markets
#' with separate parameters). A county-draw is rejected when 09 cannot invert
#' gamma for some salon with a positive S-Index (production's check stops 09),
#' or when 13's baseline equilibrium has not cleared by the time the solve
#' stops (3-hour limit, or every solver method exhausted) or 13 as a whole hit
#' its 6-hour limit; there is no pre-screen. A county-draw that crashed twice
#' (a crashed step is rerun once) is counted separately from rejections, and so
#' is one whose job hit the 16-hour wall and whose 4-day rerun (listed in
#' <JMP_DRAW_ROOT>/reruns.txt) did not finish either. A county-draw whose
#' pipeline completed is usable (23b status "ok"). A usable county-draw contributes
#' to a counterfactual cell (counterfactual x Reallocation/Reorganization) if
#' that cell cleared (after the one warm-start retry). Rejection counts by
#' reason are reported in the draw-accounting table. Percentiles are used
#' rather than standard deviations because the outcomes depend on 1/rho, whose
#' draws have heavy tails. The intervals are conditional on the draw being
#' usable; see docs/parameter_draw_counterfactuals.md.
#'
#' Inputs:  <JMP_DRAW_ROOT>/results/d0000_c<county>.rds, d0001_c<county>.rds, ...
#'          <JMP_DRAW_ROOT>/logs/<label>/09.log (kept logs of county-draws that failed in 09)
#'          <JMP_DRAW_ROOT>/reruns.txt (optional: county-draws rerun after the 16-hour wall)
#'          results/data/23_parameter_draws.rds
#' Outputs: results/out/tables/23_tot_counterfactuals_ci.tex
#'          results/out/tables/23_bytype_counterfactuals_ci.tex
#'          results/out/tables/23_draw_diagnostics.tex
#'          results/out/tables/23_draw_cell_validity.tex
#'          results/out/tables/23_counterfactual_draw_summary.csv
#'          results/data/23_draw_summary.rds
#' =============================================================================

suppressPackageStartupMessages({
  library("data.table")
  library("kableExtra")
})
source("config.R")

draw_root <- Sys.getenv("JMP_DRAW_ROOT")
stopifnot(nzchar(draw_root))
level <- as.numeric(Sys.getenv("JMP_DRAW_CI_LEVEL", unset = "0.95"))
n_boot <- as.integer(Sys.getenv("JMP_DRAW_MC_BOOT", unset = "2000"))
draw_info <- readRDS(file.path("results", "data", "23_parameter_draws.rds"))
n_w <- CONFIG$n_worker_types
table_dir <- file.path("results", "out", "tables")
ensure_directory(table_dir)

county_display_name <- function(cnty) {
  ifelse(cnty == "17031", "Cook", ifelse(cnty == "36061", "New York", "Los Angeles"))
}
version_to_cf <- c("Management Diffusion" = "14", "Sales Tax" = "15",
                   "Immigration" = "16", "Incr. Concentration" = "17")

counties <- as.character(CONFIG$counties)
points <- lapply(counties, function(cn) {
  p <- readRDS(file.path(draw_root, "results", paste0("d0000_c", cn, ".rds")))
  stopifnot(identical(p$status, "ok"), !is.null(p$numbers), identical(p$county, cn))
  p
})

## One row per county-draw.
runs <- CJ(draw_id = seq_len(draw_info$n_draws), county = counties)
runs[, file := file.path(draw_root, "results", sprintf("d%04d_c%s.rds", draw_id, county))]
runs[, present := file.exists(file)]
message("County-draw results present: ", sum(runs$present), " of ", nrow(runs))
keep_fields <- c("draw_id", "county", "status", "reject_reason", "n_crashes",
                 "baseline", "cf_pass1", "cf_final", "retried", "numbers", "total_minutes")
results <- lapply(runs[present == TRUE]$file, function(f) readRDS(f)[keep_fields])
run_ids <- runs[present == TRUE, .(draw_id, county)]
stopifnot(identical(vapply(results, `[[`, integer(1), "draw_id"), run_ids$draw_id),
          identical(vapply(results, `[[`, character(1), "county"), run_ids$county))
runs[, status := NA_character_]
runs[present == TRUE, status := vapply(results, `[[`, character(1), "status")]
runs[present == FALSE, status := "missing"]
runs[, time_limit := FALSE]
runs[present == TRUE, time_limit := vapply(results, function(r)
  !is.null(r$baseline) && any(r$baseline$method %in% "time_limit"), logical(1))]
runs[, limit_13 := FALSE]
runs[present == TRUE, limit_13 := vapply(results, function(r)
  identical(r$reject_reason, "13_time_limit"), logical(1))]
runs[, n_crashes := 0L]
runs[present == TRUE, n_crashes := vapply(results, function(r)
  if (is.null(r$n_crashes)) 0L else as.integer(r$n_crashes), integer(1))]
runs[, minutes := NA_real_]
runs[present == TRUE, minutes := vapply(results, function(r) as.numeric(r$total_minutes), numeric(1))]

## 09 stops on production's check that every salon without an inverted gamma
## has an S-Index of 0; at some draws gamma cannot be inverted for a salon with
## a positive S-Index. Such a county-draw is a rejection (the model cannot
## rationalize that salon at the draw), told apart from other 09 errors by the
## kept 09 log. 09 runs on all three counties, so it rejects the draw everywhere.
gamma_msg <- "is.na(gamma_invert)]$s_index == 0) is not TRUE"
runs[, gamma_fail := FALSE]
runs[status == "failed_09", gamma_fail := vapply(sprintf("d%04d_c%s", draw_id, county), function(lab) {
  f <- file.path(draw_root, "logs", lab, "09.log")
  if (!file.exists(f)) {
    warning("no kept 09 log for ", lab, "; counted as a pipeline error", call. = FALSE)
    return(FALSE)
  }
  any(grepl(gamma_msg, readLines(f, warn = FALSE), fixed = TRUE))
}, logical(1))]
runs[gamma_fail == TRUE, status := "rejected_gamma"]

## County-draws whose array task hit the 16-hour wall were rerun once with a
## 4-day wall (<root>/reruns.txt: county, draw, array job, rerun job). A rerun
## without a result is "cf_not_finished"; a rerun with a result is classified
## like any other county-draw.
rerun_file <- file.path(draw_root, "reruns.txt")
reruns <- if (file.exists(rerun_file) && file.size(rerun_file) > 0) {
  fread(rerun_file, header = FALSE, col.names = c("county", "draw_id", "array_job", "rerun_job"),
        colClasses = c("character", "integer", "character", "character"))
} else data.table(county = character(), draw_id = integer())
runs[, rerun_timeout := paste(county, draw_id) %in% paste(reruns$county, reruns$draw_id)]
runs[status == "missing" & rerun_timeout == TRUE, status := "cf_not_finished"]

## ---------------------------------------------------------------------------
## Long tables of outcomes and of cell validity.
## ---------------------------------------------------------------------------
tot_long <- function(res) {
  t <- copy(res$numbers$tot)
  t <- melt(t, id.vars = c("version", "county"), variable.name = "key", value.name = "value")
  t[, measure := ifelse(grepl("^pct_sindex", key), "S-Index Change", "Prod. Change")]
  t[, sol_type := sub(".*_", "", key)]
  t[, key := NULL]
  t[, county := as.character(county)]
  t
}
bytype_long <- function(res) {
  b <- copy(res$numbers$bytype)
  b <- b[, c("county", "sol_type", "version", paste0("prod", seq_len(n_w)),
             paste0("wage", seq_len(n_w))), with = FALSE]
  b <- melt(b, id.vars = c("county", "sol_type", "version"), variable.name = "key",
            value.name = "value")
  b[, skill_set := as.integer(sub("^[a-z]+", "", key))]
  b[, measure := ifelse(grepl("^prod", key), "Prod.", "Wage ($)")]
  b[, key := NULL]
  b[, county := as.character(county)]
  b[, sol_type := as.character(sol_type)]
  b
}
cell_validity <- function(res) {
  grid <- CJ(version = names(version_to_cf), county = res$county,
             sol_type = c("realloc", "reorg"))
  grid[, `:=`(completed = identical(res$status, "ok"), baseline_ok = FALSE,
              pass1_ok = FALSE, final_ok = FALSE, retried = FALSE)]
  if (!is.null(res$baseline)) {
    b_ok <- res$baseline[, .(county, ok = converged %in% TRUE & is.finite(fval))]
    grid[b_ok, baseline_ok := i.ok, on = "county"]
  }
  for (v in names(version_to_cf)) {
    k <- version_to_cf[[v]]
    for (nm in c("pass1", "final")) {
      w <- res[[paste0("cf_", nm)]][[k]]
      if (is.null(w)) next
      ok_key <- paste(w$county, w$sol_type)
      ok_val <- w$converged %in% TRUE & is.finite(w$fval)
      col <- paste0(nm, "_ok")
      grid[version == v, (col) := {
        m <- ok_val[match(paste(county, sol_type), ok_key)]
        !is.na(m) & m
      }]
    }
    if (!is.null(res$retried) && nrow(res$retried) > 0L) {
      rt <- res$retried[cf == k]
      grid[version == v & paste(county, sol_type) %in% paste(rt$county, rt$sol_type), retried := TRUE]
    }
  }
  grid[, valid := completed & baseline_ok & final_ok]
  grid
}

validity <- rbindlist(lapply(seq_along(results), function(i) {
  v <- cell_validity(results[[i]]); v[, draw_id := run_ids$draw_id[i]]; v
}))
ok_results <- vapply(results, function(r) identical(r$status, "ok") && !is.null(r$numbers), logical(1))
tot_all <- rbindlist(lapply(which(ok_results), function(i) {
  t <- tot_long(results[[i]]); stopifnot(all(t$county == run_ids$county[i]))
  t[, draw_id := run_ids$draw_id[i]]; t
}))
bytype_all <- rbindlist(lapply(which(ok_results), function(i) {
  b <- bytype_long(results[[i]]); b[, draw_id := run_ids$draw_id[i]]; b
}))
tot_all <- merge(tot_all, validity[, .(draw_id, version, county, sol_type, valid)],
                 by = c("draw_id", "version", "county", "sol_type"))
bytype_all <- merge(bytype_all, validity[, .(draw_id, version, county, sol_type, valid)],
                    by = c("draw_id", "version", "county", "sol_type"))

tot_point <- rbindlist(lapply(points, tot_long))
setnames(tot_point, "value", "point")
bytype_point <- rbindlist(lapply(points, bytype_long))
setnames(bytype_point, "value", "point")
stopifnot(!anyDuplicated(tot_point[, .(version, county, sol_type, measure)]))

## ---------------------------------------------------------------------------
## Percentile summaries (with bootstrap Monte Carlo error on the endpoints).
## ---------------------------------------------------------------------------
alpha <- 1 - level
summ <- function(x, pt) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n == 0L) {
    return(list(n_valid = 0L, median = NA_real_, lo = NA_real_, hi = NA_real_,
                lo90 = NA_real_, hi90 = NA_real_, mean = NA_real_, sd = NA_real_,
                share_same_sign = NA_real_, mc_se_lo = NA_real_, mc_se_hi = NA_real_))
  }
  q <- quantile(x, c(alpha / 2, 1 - alpha / 2, 0.05, 0.95, 0.5), names = FALSE, type = 7)
  bq <- replicate(n_boot, quantile(sample(x, n, replace = TRUE), c(alpha / 2, 1 - alpha / 2),
                                   names = FALSE, type = 7))
  list(n_valid = n, median = q[5], lo = q[1], hi = q[2], lo90 = q[3], hi90 = q[4],
       mean = mean(x), sd = sd(x),
       share_same_sign = if (is.finite(pt) && pt != 0) mean(sign(x) == sign(pt)) else NA_real_,
       mc_se_lo = sd(bq[1, ]), mc_se_hi = sd(bq[2, ]))
}
set.seed(20261118)
tot_summary <- tot_all[valid == TRUE][tot_point, on = c("version", "county", "sol_type", "measure")]
tot_summary <- tot_summary[, summ(value, point[1]), by = .(version, county, sol_type, measure, point)]
bytype_summary <- bytype_all[valid == TRUE][bytype_point,
                                            on = c("version", "county", "sol_type", "measure", "skill_set")]
bytype_summary <- bytype_summary[, summ(value, point[1]),
                                 by = .(version, county, sol_type, measure, skill_set, point)]

## ---------------------------------------------------------------------------
## Tables.
## ---------------------------------------------------------------------------
fmt <- function(x, d) ifelse(is.finite(x), formatC(round(x, d), format = "f", digits = d), "--")
fmt_ci <- function(lo, hi, d) ifelse(is.finite(lo) & is.finite(hi),
                                     paste0("[", fmt(lo, d), ", ", fmt(hi, d), "]"), "")
ci_label <- paste0(round(100 * level), "\\% interval")

## (1) Firm-level table: same rows/columns as 18_tot_counterfactuals.tex, with
## the interval on the line below each point estimate.
tw <- dcast(tot_summary, version + county ~ measure + sol_type,
            value.var = c("point", "lo", "hi"))
setorder(tw, version, county)
col_keys <- c("S-Index Change_realloc", "Prod. Change_realloc",
              "S-Index Change_reorg", "Prod. Change_reorg")
rows <- list()
for (i in seq_len(nrow(tw))) {
  r <- tw[i]
  rows[[length(rows) + 1L]] <- c(county_display_name(r$county), r$version,
    vapply(col_keys, function(k) fmt(r[[paste0("point_", k)]], 3), character(1)))
  rows[[length(rows) + 1L]] <- c("", "",
    vapply(col_keys, function(k) fmt_ci(r[[paste0("lo_", k)]], r[[paste0("hi_", k)]], 3), character(1)))
}
tot_tex <- as.data.table(do.call(rbind, rows))
setnames(tot_tex, c("County", "Counterfactual", "S-Index Change", "Prod. Change",
                    "S-Index Change", "Prod. Change"))
out <- kable(tot_tex, "latex", align = "c", booktabs = TRUE, linesep = c("", "\\addlinespace"),
             escape = FALSE, caption = NA, label = NA)
out <- add_header_above(out, c(" ", " ", "Reallocation" = 2, "Reorganization" = 2))
cat(out, file = file.path(table_dir, "23_tot_counterfactuals_ci.tex"))

## (2) By-skill-set table (Reorganization, as in 18_bytype_counterfactuals.tex).
bw <- bytype_summary[sol_type == "reorg"]
bw[, county_name := county_display_name(county)]
rows <- list()
for (v in sort(unique(bw$version))) {
  for (cn in sort(unique(bw$county_name))) {
    s <- bw[version == v & county_name == cn]
    if (nrow(s) == 0L) next
    pt <- c(); ci <- c()
    for (k in seq_len(n_w)) {
      p <- s[skill_set == k & measure == "Prod."]
      w <- s[skill_set == k & measure == "Wage ($)"]
      pt <- c(pt, fmt(p$point, 3), fmt(w$point, 2))
      ci <- c(ci, fmt_ci(p$lo, p$hi, 3), fmt_ci(w$lo, w$hi, 2))
    }
    rows[[length(rows) + 1L]] <- c(v, cn, pt)
    rows[[length(rows) + 1L]] <- c("", "", ci)
  }
}
by_tex <- as.data.table(do.call(rbind, rows))
setnames(by_tex, c("Counterfactual", "County", rep(c("Prod.", "Wage (\\$)"), n_w)))
out <- kable(by_tex, "latex", align = "c", booktabs = TRUE, linesep = c("", "\\addlinespace"),
             escape = FALSE, caption = NA, label = NA)
out <- add_header_above(out, c(" ", " ", setNames(rep(2, n_w), paste0("Skill Set ", seq_len(n_w)))))
cat(out, file = file.path(table_dir, "23_bytype_counterfactuals_ci.tex"))

## (3) Draw accounting, per county. Every accepted parameter draw is run once
## per county; a county-draw is rejected when gamma cannot be inverted for some
## salon in 09, or when its baseline equilibrium did not clear in 13 (3-hour
## solve limit, 6-hour limit on 13 as a whole, or solver exhausted), and
## otherwise is usable once its pipeline completed. A step that crashes is
## rerun once; a county-draw whose rerun crashed too is its own category
## ("crashed_<step>"). A county-draw whose job hit the 16-hour wall is rerun
## once with a 4-day wall; one that still has no result is its own category.
pct <- function(n, d) sprintf("%d (%.1f\\%%)", n, 100 * n / d)
acc <- runs[, .(
  gamma = sum(status == "rejected_gamma"),
  baseline = sum(status == "rejected_baseline"),
  baseline_tl = sum(status == "rejected_baseline" & time_limit),
  baseline_13 = sum(status == "rejected_baseline" & limit_13),
  crashed = sum(startsWith(status, "crashed_")),
  rerun = sum(n_crashes > 0L),
  cf_unfinished = sum(status == "cf_not_finished"),
  failed = sum(!(status %in% c("ok", "rejected_gamma", "rejected_baseline", "missing", "cf_not_finished")) &
                 !startsWith(status, "crashed_")),
  missing = sum(status == "missing"),
  timeout_rerun = sum(rerun_timeout),
  usable = sum(status == "ok")
), by = county]
acc <- acc[match(counties, county)]
all_three <- runs[, .(ok = all(status == "ok")), by = draw_id][, sum(ok)]
nd <- draw_info$n_draws
diag_rows <- data.table(Item = c(
  "Candidate parameter draws",
  "Rejected: $\\rho \\geq 0$ in some county",
  "Parameter draws run (each county separately)",
  "Rejected: $\\gamma$ cannot be inverted for some salon",
  "Rejected: baseline equilibrium not found",
  "\\quad of which: solve stopped at the 3-hour limit",
  "\\quad of which: step 13 stopped at the 6-hour limit",
  "Crashed (twice: first attempt and its rerun)",
  "Counterfactuals unfinished after a 4-day rerun",
  "Failed (pipeline error)",
  "Missing (job did not finish)",
  "Usable county-draws",
  "Usable in all three counties",
  "Memo: county-draws with a step rerun after a crash",
  "Memo: county-draws rerun with a 4-day limit after the 16-hour limit"))
for (j in seq_along(counties)) {
  a <- acc[j]
  diag_rows[, (county_display_name(counties[j])) := c(
    as.character(draw_info$n_candidates),
    sprintf("%d (%.1f\\%%)", draw_info$n_rejected, 100 * draw_info$rejection_rate),
    as.character(nd),
    pct(a$gamma, nd),
    pct(a$baseline, nd), as.character(a$baseline_tl), as.character(a$baseline_13),
    pct(a$crashed, nd), as.character(a$cf_unfinished), as.character(a$failed),
    as.character(a$missing), pct(a$usable, nd),
    pct(all_three, nd), as.character(a$rerun), as.character(a$timeout_rerun))]
}
out <- kable(diag_rows, "latex", align = c("l", rep("r", length(counties))), booktabs = TRUE,
             linesep = "", escape = FALSE, caption = NA, label = NA)
cat(out, file = file.path(table_dir, "23_draw_diagnostics.tex"))
status_counts <- runs[, .N, by = .(county, status)]
message("County-draw status counts:")
print(dcast(status_counts, status ~ county, value.var = "N", fill = 0L))
message("Usable in all three counties: ", all_three, " of ", nd)

## (4) Usable draws per cell: valid / attempted (number rescued by the retry).
vc <- validity[, .(valid = sum(valid), completed = sum(completed & baseline_ok),
                   rescued = sum(valid & retried & !pass1_ok)),
               by = .(version, county, sol_type)]
vc[, entry := sprintf("%d / %d (%d)", valid, completed, rescued)]
vc[, Equilibrium := ifelse(sol_type == "realloc", "Reallocation", "Reorganization")]
vc[, county_name := county_display_name(county)]
vw <- dcast(vc, version + Equilibrium ~ county_name, value.var = "entry")
setnames(vw, "version", "Counterfactual")
setcolorder(vw, intersect(c("Counterfactual", "Equilibrium", "Cook", "New York", "Los Angeles"), names(vw)))
out <- kable(vw, "latex", align = "c", booktabs = TRUE, linesep = "", escape = FALSE,
             caption = NA, label = NA)
cat(out, file = file.path(table_dir, "23_draw_cell_validity.tex"))

## (5) Long CSV + rds.
csv <- rbind(
  tot_summary[, .(table = "tot", version, county = county_display_name(county),
                  equilibrium = sol_type, measure, skill_set = NA_integer_, point, n_valid,
                  median, lo, hi, lo90, hi90, mean, sd, share_same_sign, mc_se_lo, mc_se_hi)],
  bytype_summary[, .(table = "bytype", version, county = county_display_name(county),
                     equilibrium = sol_type, measure, skill_set, point, n_valid,
                     median, lo, hi, lo90, hi90, mean, sd, share_same_sign, mc_se_lo, mc_se_hi)]
)
setnames(csv, c("lo", "hi"), paste0(c("lo", "hi"), round(100 * level)))
fwrite(csv, file.path(table_dir, "23_counterfactual_draw_summary.csv"))
saveRDS(list(tot_summary = tot_summary, bytype_summary = bytype_summary,
             tot_draws = tot_all, bytype_draws = bytype_all, validity = validity,
             status = status_counts, runs = runs[, !"file"], accounting = acc,
             usable_all_three = all_three, level = level, draw_root = draw_root,
             n_present = sum(runs$present), created_at = Sys.time()),
        file.path("results", "data", "23_draw_summary.rds"))
message("Wrote 23_* tables to ", table_dir)
print(tot_summary[, .(version, county, sol_type, measure, point = round(point, 3),
                      lo = round(lo, 3), hi = round(hi, 3), n_valid)])
