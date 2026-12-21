## Pre-run checks for the parameter-draw counterfactuals (23a/23b/23c).
##
## Usage (from the project root):
##   Rscript diagnostics/param_draw_checks.R equiv     <root>  # check 0
##   Rscript diagnostics/param_draw_checks.R reference <root>  # check 1
##   Rscript diagnostics/param_draw_checks.R fe        <root>  # check 2
##   Rscript diagnostics/param_draw_checks.R pilot     <root>  # check 3 (county mode)
##   Rscript diagnostics/param_draw_checks.R county    <root> <joint_root>
##   Rscript diagnostics/param_draw_checks.R timelimit <root> <label> <limit_min>
##   Rscript diagnostics/param_draw_checks.R total13   <root> <label> <limit_min>
##   Rscript diagnostics/param_draw_checks.R crash     <root_once> <root_twice> <label> <compare_root>
## Each prints PASS/FAIL lines and exits non-zero if any check fails.
##
## check 0 (equiv): with the new flags unset, the edited 09/12/13/18 produce
##   exactly the outputs of the pre-edit copies (<root>/equiv/{orig,new}/snap),
##   and 18's tables equal the worktree's current ones.
## check 1 (reference): the point estimate run in draw mode (<root>/work/d0000,
##   kept) reproduces the worktree's Nov 13-14 outputs: focus-quarter gammas and
##   B exactly, baseline and counterfactual wages to 1e-4, and every entry of the
##   two 18 tables at the displayed precision.
## check 2 (fe): the point estimate with only the 33 demand intercepts replaced
##   (<root>/work/d0001_fe) gives identical outputs to d0000.
## check 3 (pilot): every pilot county-draw (<root>/results/dXXXX_c<county>.rds)
##   ended with a recorded outcome: usable ("ok"), rejected ("rejected_baseline":
##   baseline not cleared when the solve stopped, or 13 stopped at its 6-hour
##   limit), or crashed twice ("crashed_<step>", the separate category, user
##   decision 2026-11-19); none failed with an R error or went missing; each
##   finished inside the Slurm budget (PILOT_BUDGET_MIN, default 960 = the 16-hour
##   wall). Uncleared counterfactual cells in usable county-draws are reported
##   (INFO), not failed: 23c drops them per cell.
## county: the point estimate run one county at a time (<root>/results/
##   d0000_c<county>.rds) reproduces the three-county run (<joint_root>/results/
##   d0000.rds): baseline and counterfactual wages to 1e-4 (check 1's standard;
##   the solves stop at max|r| ~1e-9, so tiny input differences move wages by
##   ~1e-6), and the 18 numbers to 1e-4.
## timelimit: a county-draw run with a short JMP_CF13_SOLVE_TIME_LIMIT_MIN was
##   rejected at the limit, kept its best point, and 13 stopped on time.
## total13: a county-draw run with a short JMP_DRAW_13_TIME_LIMIT_MIN had 13
##   stopped by timeout on time (SIGTERM sufficed, exit 124), was rejected with
##   reject_reason "13_time_limit", skipped 14-18, and left no 13 process behind
##   (<root>/orphans_<label>.txt, written by the job after 23b exits).
## crash: JMP_DRAW_TEST_CRASH makes 13 segfault. <root_once> (13:1): the rerun
##   completes, the county-draw is usable and equals <compare_root>'s run of the
##   same label (wages and 18 numbers to 1e-6). <root_twice> (13:1,13:2): status
##   "crashed_13", 14-18 skipped, both attempts' logs kept.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
root <- args[2]
stopifnot(mode %in% c("equiv", "reference", "fe", "pilot", "county", "timelimit", "total13", "crash"),
          dir.exists(root))
wt <- getwd()
failures <- 0L
report <- function(ok, what, detail = "") {
  cat(sprintf("%s  %s%s\n", if (isTRUE(ok)) "PASS" else "FAIL", what,
              if (nzchar(detail)) paste0("  [", detail, "]") else ""))
  if (!isTRUE(ok)) failures <<- failures + 1L
}
same_rds <- function(a, b) {
  x <- readRDS(a); y <- readRDS(b)
  isTRUE(all.equal(x, y, tolerance = 0, check.attributes = TRUE)) || identical(x, y)
}
## Fully identical file contents (md5) or, for .rds, identical objects.
compare_dirs <- function(da, db, label) {
  fa <- sort(list.files(da, recursive = TRUE))
  fb <- sort(list.files(db, recursive = TRUE))
  fa <- setdiff(fa, "script_md5.txt"); fb <- setdiff(fb, "script_md5.txt")
  report(identical(fa, fb), paste(label, "same set of output files"),
         paste(length(fa), "files"))
  for (f in intersect(fa, fb)) {
    pa <- file.path(da, f); pb <- file.path(db, f)
    if (unname(tools::md5sum(pa)) == unname(tools::md5sum(pb))) {
      report(TRUE, paste(label, f), "byte-identical")
    } else if (grepl("\\.rds$", f)) {
      report(same_rds(pa, pb), paste(label, f), "md5 differs; compared as R objects")
    } else {
      report(FALSE, paste(label, f), "content differs")
    }
  }
}
tex_rows <- function(path) {
  x <- readLines(path)
  body <- x[(grep("\\\\midrule", x)[1] + 1):(grep("\\\\bottomrule", x)[1] - 1)]
  lapply(strsplit(sub("\\\\\\\\\\s*$", "", body), "&"), trimws)
}
county_display_name <- function(cnty) {
  ifelse(cnty == "17031", "Cook", ifelse(cnty == "36061", "New York", "Los Angeles"))
}
## Per value: format() on a vector pads to a common width (" 0.015"), while the
## shipped .tex cells are trimmed. 18 formats whole columns, so trim here too.
fmt <- function(x, d) vapply(x, function(v) trimws(format(round(v, d), nsmall = d)), character(1), USE.NAMES = FALSE)

if (mode == "equiv") {
  o <- file.path(root, "equiv", "orig", "snap"); n <- file.path(root, "equiv", "new", "snap")
  md5_in <- function(snap, script) sub(" .*", "", grep(script, readLines(file.path(snap, "script_md5.txt")), value = TRUE))
  for (step in c("09", "12")) {
    script <- if (step == "09") "09_invert_gammas.R" else "12_validate.R"
    report(identical(md5_in(n, script), unname(tools::md5sum(file.path(wt, script)))),
           paste0("[", step, "] new side ran the current ", script))
    report(identical(md5_in(o, script), unname(tools::md5sum(file.path(root, "orig_snapshot", script)))),
           paste0("[", step, "] orig side ran the pre-edit ", script))
    compare_dirs(file.path(o, step), file.path(n, step), paste0("[", step, "]"))
  }
  ## 18 from the standalone rerun (diagnostics/param_draw_equivalence_18.sh).
  n18 <- file.path(root, "equiv", "new18", "snap")
  cur18 <- unname(tools::md5sum(file.path(wt, "18_counterfactual_summary.R")))
  ran18 <- sub(" .*", "", readLines(file.path(n18, "script_md5.txt"))[1])
  report(identical(cur18, ran18), "[18] rerun used the current 18_counterfactual_summary.R")
  compare_dirs(file.path(o, "18"), file.path(n18, "18"), "[18]")
  ## 13: 13-only reruns on orig's 09/12 outputs (EQUIV_ONLY13=1). The pair of
  ## sides compared is EQUIV13_ORIG / EQUIV13_NEW (default orig / new13); the
  ## orig side must have run the snapshot copy, the new side the current file.
  s13o <- Sys.getenv("EQUIV13_ORIG", unset = "orig")
  s13n <- Sys.getenv("EQUIV13_NEW", unset = "new13")
  o13 <- file.path(root, "equiv", s13o, "snap"); n13 <- file.path(root, "equiv", s13n, "snap")
  md5_of <- function(snap) sub(" .*", "", grep("13_counterfactual_prep", readLines(file.path(snap, "script_md5.txt")), value = TRUE))
  cur <- unname(tools::md5sum(file.path(wt, "13_counterfactual_prep.R")))
  orig13 <- unname(tools::md5sum(file.path(root, "orig_snapshot", "13_counterfactual_prep.R")))
  report(identical(md5_of(n13), cur), paste0("[13] side ", s13n, " ran the current 13_counterfactual_prep.R"))
  report(identical(md5_of(o13), orig13), paste0("[13] side ", s13o, " ran the pre-edit 13_counterfactual_prep.R"))
  set_o <- file.path(o13, "settings.txt"); set_n <- file.path(n13, "settings.txt")
  report(file.exists(set_o) && file.exists(set_n) && identical(readLines(set_o), readLines(set_n)),
         "[13] both sides ran with the same solver settings",
         if (file.exists(set_n)) readLines(set_n)[1] else "settings.txt missing")
  compare_dirs(file.path(o13, "13"), file.path(n13, "13"), paste0("[13 ", s13o, " vs ", s13n, "]"))
  for (f in c("18_tot_counterfactuals.tex", "18_bytype_counterfactuals.tex")) {
    a <- file.path(n18, "18", f); b <- file.path(wt, "results", "out", "tables", f)
    report(unname(tools::md5sum(a)) == unname(tools::md5sum(b)),
           paste("[18] default run reproduces worktree", f))
  }
  for (f in c("09_withgammas.rds", "12_data_for_counterfactuals.rds")) {
    step <- substr(f, 1, 2)
    a <- file.path(n, step, f); b <- file.path(wt, "results", "data", f)
    report(same_rds(a, b), paste0("[", step, "] default run reproduces worktree ", f))
  }
}

if (mode == "reference") {
  d0 <- file.path(root, "work", "d0000")
  res <- readRDS(file.path(root, "results", "d0000.rds"))
  report(identical(res$status, "ok"), "d0000 status ok", res$status)
  ## 09 / 12: focus rows identical to the full Nov 13 run.
  for (f in c("09_withgammas.rds", "12_data_for_counterfactuals.rds")) {
    a <- as.data.table(readRDS(file.path(d0, "results", "data", f)))
    b <- as.data.table(readRDS(file.path(wt, "results", "data", f)))
    b <- b[quarter_year == unique(a$quarter_year)]
    setkey(a, location_id); setkey(b, location_id)
    cols <- intersect(names(a), names(b))
    report(nrow(a) == nrow(b) && isTRUE(all.equal(a[, ..cols], b[, ..cols], tolerance = 0)),
           paste("[ref] focus-only", f, "equals the full run's focus rows"),
           paste(nrow(a), "rows"))
  }
  wcols <- paste0("w", 1:5)
  ## 13 baseline wages.
  ref13 <- as.data.table(readRDS(file.path(wt, "results", "data", "counterfactuals", "13_initial_wages.rds")))
  ref13 <- ref13[is.finite(w1)]; ref13[, county := as.character(county)]
  m <- merge(res$baseline, ref13, by = "county", suffixes = c("", ".ref"))
  dw <- max(abs(as.matrix(m[, ..wcols]) - as.matrix(m[, paste0(wcols, ".ref"), with = FALSE])))
  report(nrow(m) == 3L && all(m$converged) && dw < 1e-4,
         "[ref] baseline wages match Nov 14 (13)", sprintf("max |dw| = %.3g; fval %s", dw,
                                                           paste(signif(m$fval, 2), collapse = ", ")))
  ## 14-17 wages.
  files <- c("14" = "14_wages_diffusion.rds", "15" = "15_wages_salestax.rds",
             "16" = "16_wages_immigration.rds", "17" = "17_wages_merger.rds")
  for (k in names(files)) {
    r <- as.data.table(readRDS(file.path(wt, "results", "data", "counterfactuals", files[[k]])))
    r <- r[is.finite(w1)]; r[, `:=`(county = as.character(county), sol_type = as.character(sol_type))]
    m <- merge(res$cf_final[[k]], r, by = c("county", "sol_type"), suffixes = c("", ".ref"))
    dw <- max(abs(as.matrix(m[, ..wcols]) - as.matrix(m[, paste0(wcols, ".ref"), with = FALSE])))
    report(nrow(m) == 6L && all(m$converged) && dw < 1e-4,
           paste0("[ref] ", k, " counterfactual wages match Nov 14"),
           sprintf("max |dw| = %.3g; max fval %.2g", dw, max(m$fval)))
  }
  ## 18 tables at displayed precision.
  tot <- copy(res$numbers$tot)
  tot_rows <- tex_rows(file.path(wt, "results", "out", "tables", "18_tot_counterfactuals.tex"))
  setorder(tot, version, county)
  mism <- 0L; maxd <- 0
  for (i in seq_len(nrow(tot))) {
    shipped <- tot_rows[[i]]
    stopifnot(shipped[1] == county_display_name(tot$county[i]), shipped[2] == tot$version[i])
    vals <- unlist(tot[i, .(pct_sindex_realloc, pct_prod_realloc, pct_sindex_reorg, pct_prod_reorg)])
    mism <- mism + sum(fmt(vals, 3) != shipped[3:6])
    maxd <- max(maxd, abs(vals - as.numeric(shipped[3:6])))
  }
  report(mism == 0L, "[ref] 18_tot entries identical at 3 decimals",
         sprintf("%d mismatches of %d; max |diff| vs printed %.2g", mism, 4L * nrow(tot), maxd))
  by <- copy(res$numbers$bytype)[sol_type == "reorg"]
  by[, County := county_display_name(county)]
  setorder(by, version, County)
  by_rows <- tex_rows(file.path(wt, "results", "out", "tables", "18_bytype_counterfactuals.tex"))
  mism <- 0L
  for (i in seq_len(nrow(by))) {
    shipped <- by_rows[[i]]
    stopifnot(shipped[1] == by$version[i], shipped[2] == by$County[i])
    mine <- as.vector(rbind(fmt(unlist(by[i, paste0("prod", 1:5), with = FALSE]), 3),
                            fmt(unlist(by[i, paste0("wage", 1:5), with = FALSE]), 2)))
    mism <- mism + sum(mine != shipped[3:12])
  }
  report(mism == 0L, "[ref] 18_bytype entries identical at displayed precision",
         sprintf("%d mismatches of %d", mism, 10L * nrow(by)))
  cat(sprintf("d0000 runtime: %.1f min; steps: %s\n", res$total_minutes,
              paste(sprintf("%s=%.1fm", res$steps$step, res$steps$secs / 60), collapse = " ")))
}

if (mode == "fe") {
  a <- readRDS(file.path(root, "results", "d0000.rds"))
  b <- readRDS(file.path(root, "results", "d0001_fe.rds"))
  fe <- readRDS(file.path(wt, "results", "data", "23_parameter_draws.rds"))$index$fe
  report(any(a$theta[fe] != b$theta[fe]) && identical(a$theta[-fe], b$theta[-fe]),
         "[fe] runs differ only in the 33 demand intercepts")
  for (part in c("baseline", "numbers")) {
    report(identical(a[[part]], b[[part]]), paste0("[fe] identical ", part))
  }
  for (k in names(a$cf_final)) report(identical(a$cf_final[[k]], b$cf_final[[k]]),
                                      paste0("[fe] identical ", k, " counterfactual wages"))
  da <- file.path(root, "work", "d0000", "results", "data")
  db <- file.path(root, "work", "d0001_fe", "results", "data")
  for (f in c("09_withgammas.rds", "12_data_for_counterfactuals.rds",
              file.path("counterfactuals", c("13_working_data.rds", "13_prod_initial.rds",
                                             "14_prod_diffusion.rds", "15_prod_salestax.rds",
                                             "16_prod_immigration.rds", "17_prod_merger.rds")))) {
    report(same_rds(file.path(da, f), file.path(db, f)), paste("[fe] identical", f))
  }
}

if (mode == "pilot") {
  info <- readRDS(file.path(wt, "results", "data", "23_parameter_draws.rds"))
  budget_min <- as.numeric(Sys.getenv("PILOT_BUDGET_MIN", unset = "960"))
  counties <- c("17031", "36061", "6037")
  cells_ok <- 0L; cells_n <- 0L
  for (id in info$pilot_ids) for (cn in counties) {
    lab <- sprintf("d%04d_c%s", id, cn)
    p <- file.path(root, "results", paste0(lab, ".rds"))
    if (!file.exists(p)) { report(FALSE, paste("[pilot]", lab, "result present")); next }
    r <- readRDS(p)
    b <- r$baseline
    st13 <- r$steps[step == "13"]
    detail <- sprintf("status %s%s; baseline %s (method %s, max|r| %s); 13 %.0f min; total %.0f min; crashes %d",
                      r$status,
                      if (!is.null(r$reject_reason) && !is.na(r$reject_reason)) paste0(" (", r$reject_reason, ")") else "",
                      if (is.null(b)) "none" else if (isTRUE(all(b$converged))) "cleared" else "NOT cleared",
                      if (is.null(b)) "-" else paste(b$method, collapse = ","),
                      if (is.null(b)) "-" else sprintf("%.2g", max(b$fval)),
                      if (nrow(st13)) sum(st13$secs) / 60 else NA_real_, r$total_minutes,
                      sum(r$steps$outcome %in% "crash"))
    if (identical(r$status, "ok")) {
      cells <- rbindlist(lapply(names(r$cf_final), function(k) r$cf_final[[k]][, cf := k]))
      n_ok <- sum(cells$converged %in% TRUE & is.finite(cells$fval))
      cells_ok <- cells_ok + n_ok; cells_n <- cells_n + nrow(cells)
      detail <- sprintf("%s; cells cleared %d/%d (retried %d)", detail, n_ok, nrow(cells),
                        if (is.null(r$retried)) 0L else nrow(r$retried))
    }
    report((r$status %in% c("ok", "rejected_baseline") || startsWith(r$status, "crashed_")) &&
             r$total_minutes < budget_min,
           paste("[pilot]", lab), detail)
  }
  cat(sprintf("INFO  [pilot] counterfactual cells cleared in usable county-draws: %d of %d\n",
              cells_ok, cells_n))
}

if (mode == "county") {
  joint_root <- args[3]
  a <- readRDS(file.path(joint_root, "results", "d0000.rds"))
  report(identical(a$status, "ok"), "[county] three-county d0000 status ok", a$status)
  wcols <- paste0("w", 1:5)
  for (cn in c("17031", "36061", "6037")) {
    b <- readRDS(file.path(root, "results", paste0("d0000_c", cn, ".rds")))
    report(identical(b$status, "ok") && identical(b$county, cn), paste0("[county ", cn, "] status ok"), b$status)
    dw <- max(abs(as.matrix(a$baseline[county == cn, ..wcols]) - as.matrix(b$baseline[, ..wcols])))
    report(nrow(b$baseline) == 1L && dw <= 1e-4, paste0("[county ", cn, "] baseline wages"),
           sprintf("max |dw| = %.3g", dw))
    for (k in names(a$cf_final)) {
      x <- a$cf_final[[k]][county == cn]; y <- b$cf_final[[k]]
      m <- merge(x, y, by = "sol_type", suffixes = c("", ".c"))
      dw <- max(abs(as.matrix(m[, ..wcols]) - as.matrix(m[, paste0(wcols, ".c"), with = FALSE])))
      report(nrow(m) == 2L && dw <= 1e-4 && identical(m$converged, m$converged.c),
             paste0("[county ", cn, "] ", k, " counterfactual wages"),
             sprintf("max |dw| = %.3g; fval %s vs %s", dw, paste(signif(m$fval, 2), collapse = ","),
                     paste(signif(m$fval.c, 2), collapse = ",")))
    }
    ta <- a$numbers$tot[as.character(county) == cn]; tb <- b$numbers$tot
    num <- setdiff(names(ta), c("version", "county"))
    setorder(ta, version); setorder(tb, version)
    d <- max(abs(as.matrix(ta[, ..num]) - as.matrix(tb[, ..num])))
    report(nrow(ta) == nrow(tb) && identical(ta$version, tb$version) && d <= 1e-4,
           paste0("[county ", cn, "] 18 firm-level numbers"), sprintf("max |diff| = %.3g", d))
    ba <- a$numbers$bytype[as.character(county) == cn]; bb <- b$numbers$bytype
    num <- c(paste0("prod", 1:5), paste0("wage", 1:5))
    setorder(ba, version, sol_type); setorder(bb, version, sol_type)
    d <- max(abs(as.matrix(ba[, ..num]) - as.matrix(bb[, ..num])))
    report(nrow(ba) == nrow(bb) && d <= 1e-4, paste0("[county ", cn, "] 18 by-skill-set numbers"),
           sprintf("max |diff| = %.3g", d))
  }
}

if (mode == "timelimit") {
  lab <- args[3]; limit_min <- as.numeric(args[4])
  r <- readRDS(file.path(root, "results", paste0(lab, ".rds")))
  b <- r$baseline
  report(identical(r$status, "rejected_baseline"), paste("[timelimit]", lab, "rejected"), r$status)
  report(identical(b$method, "time_limit") && !isTRUE(b$converged) && is.finite(b$fval) &&
           all(is.finite(as.numeric(b[, paste0("w", 1:5), with = FALSE]))),
         "[timelimit] baseline row: method time_limit, not converged, best point kept",
         sprintf("method %s; max|r| %.3g", b$method, b$fval))
  log13 <- file.path(root, "logs", lab, "13.log")
  x <- if (file.exists(log13)) readLines(log13, warn = FALSE) else character(0)
  hit <- grep("stopped at the .*-minute time limit", x, value = TRUE)
  report(length(hit) >= 1L, "[timelimit] 13 log shows the stop", if (length(hit)) hit[1] else "no line")
  st <- grep("capped stage .* min", x, value = TRUE)
  report(length(st) == 1L, "[timelimit] capped stage ended once (time spent inside the solve)",
         if (length(st)) st[1] else "no line")
  report(!any(grepl("14|15|16|17|18", r$steps$step)), "[timelimit] 14-18 skipped",
         paste(r$steps$step, collapse = ","))
}

if (mode == "total13") {
  lab <- args[3]; limit_min <- as.numeric(args[4])
  r <- readRDS(file.path(root, "results", paste0(lab, ".rds")))
  st13 <- r$steps[step == "13"]
  report(identical(r$status, "rejected_baseline") && identical(r$reject_reason, "13_time_limit"),
         paste("[total13]", lab, "rejected, reason 13_time_limit"),
         paste(r$status, r$reject_reason))
  report(nrow(st13) == 1L && identical(st13$outcome, "time_limit") && identical(st13$status, 124L),
         "[total13] 13 stopped by timeout with SIGTERM (exit 124), not rerun",
         paste0("attempts ", nrow(st13), "; outcome ", paste(st13$outcome, collapse = ","),
                "; exit ", paste(st13$status, collapse = ",")))
  report(nrow(st13) == 1L && st13$secs >= 60 * limit_min && st13$secs <= 60 * limit_min + 150,
         "[total13] 13 stopped on time", sprintf("%.1f s for a %g-minute limit", sum(st13$secs), limit_min))
  report(is.null(r$baseline) && !any(grepl("14|15|16|17|18", r$steps$step)),
         "[total13] no baseline row; 14-18 skipped", paste(r$steps$step, collapse = ","))
  of <- file.path(root, paste0("orphans_", lab, ".txt"))
  n_orphans <- if (file.exists(of)) as.integer(readLines(of, warn = FALSE)[1]) else NA_integer_
  report(identical(n_orphans, 0L), "[total13] no R process left in the job after 23b exited",
         if (is.na(n_orphans)) "no orphan count written" else paste(n_orphans, "left"))
}

if (mode == "crash") {
  root_twice <- args[3]; lab <- args[4]; compare_root <- args[5]
  a <- readRDS(file.path(root, "results", paste0(lab, ".rds")))
  st13 <- a$steps[step == "13"]
  report(identical(a$status, "ok") && identical(st13$outcome, c("crash", "ok")) &&
           identical(st13$status[1], 139L) && identical(a$n_crashes, 1L),
         paste("[crash once]", lab, "13 segfaulted (exit 139), was rerun, county-draw usable"),
         paste0(a$status, "; 13 outcomes ", paste(st13$outcome, collapse = ","),
                "; exits ", paste(st13$status, collapse = ",")))
  report(file.exists(file.path(root, "logs", lab, "13_crash1.log")),
         "[crash once] first attempt's log kept as 13_crash1.log")
  c0 <- readRDS(file.path(compare_root, "results", paste0(lab, ".rds")))
  wcols <- paste0("w", 1:5)
  dw <- max(abs(as.matrix(a$baseline[, ..wcols]) - as.matrix(c0$baseline[, ..wcols])))
  for (k in names(c0$cf_final)) {
    m <- merge(a$cf_final[[k]], c0$cf_final[[k]], by = "sol_type", suffixes = c("", ".c"))
    dw <- max(dw, abs(as.matrix(m[, ..wcols]) - as.matrix(m[, paste0(wcols, ".c"), with = FALSE])))
  }
  ta <- a$numbers$tot; tb <- c0$numbers$tot
  num <- setdiff(names(ta), c("version", "county"))
  setorder(ta, version); setorder(tb, version)
  dn <- max(abs(as.matrix(ta[, ..num]) - as.matrix(tb[, ..num])))
  ba <- a$numbers$bytype; bb <- c0$numbers$bytype
  num <- c(paste0("prod", 1:5), paste0("wage", 1:5))
  setorder(ba, version, sol_type); setorder(bb, version, sol_type)
  dn <- max(dn, abs(as.matrix(ba[, ..num]) - as.matrix(bb[, ..num])))
  report(dw <= 1e-6 && dn <= 1e-6, "[crash once] rerun result equals the uncrashed run",
         sprintf("max |dw| = %.3g; max |18 diff| = %.3g", dw, dn))
  b <- readRDS(file.path(root_twice, "results", paste0(lab, ".rds")))
  st13 <- b$steps[step == "13"]
  report(identical(b$status, "crashed_13") && identical(st13$outcome, c("crash", "crash")) &&
           identical(b$n_crashes, 2L),
         paste("[crash twice]", lab, "status crashed_13 after one rerun"),
         paste0(b$status, "; 13 outcomes ", paste(st13$outcome, collapse = ",")))
  report(!any(grepl("14|15|16|17|18", b$steps$step)), "[crash twice] 14-18 skipped",
         paste(b$steps$step, collapse = ","))
  report(all(file.exists(file.path(root_twice, "logs", lab, c("13_crash1.log", "13.log")))),
         "[crash twice] both attempts' logs kept")
}

cat(sprintf("\n%s: %d failure(s)\n", mode, failures))
quit(save = "no", status = if (failures == 0L) 0L else 1L)
