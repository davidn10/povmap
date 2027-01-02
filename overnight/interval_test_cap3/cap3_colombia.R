# xgb() with at most 3 averaged settings against the January 1 interval test with up to 8. Rules are in CRITERIA_cap3.md.
# source("interval_test_xgb.R") of January 1 first. old: the folder of that test, with its 180 files. dir: a new folder.
# January 1 fits that averaged 3 or fewer settings are the same under both limits, so they are copied.
cap3_run <- function(get_cell, settings, old, dir, limit_hours = 20, cores = 1, reps = 2:31, reps_boot = 2:11, cap = 3) {
  if (Sys.getenv("OMP_NUM_THREADS") != "1") stop("set OMP_NUM_THREADS=1 before R starts")
  if (normalizePath(old) == normalizePath(dir, mustWork = FALSE)) stop("dir must be a new folder"); dir.create(dir, FALSE, TRUE)
  k <- rbind(expand.grid(setting = settings, rep = reps_boot, boot = TRUE, stringsAsFactors = FALSE), expand.grid(setting = settings, rep = setdiff(reps, reps_boot), boot = FALSE, stringsAsFactors = FALSE))
  f <- sprintf("xgb_%s_%03d_%s.rds", gsub("[^A-Za-z0-9]", "_", k$setting), k$rep, ifelse(k$boot, "boot", "point"))
  if (!all(file.exists(file.path(old, f)))) stop("missing in the old folder: ", paste(f[!file.exists(file.path(old, f))], collapse = ", "))
  O <- lapply(file.path(old, f), readRDS); n <- vapply(O, function(z) as.integer(z$n_settings), 1L)
  cat("Settings averaged on January 1\n"); print(table(boot = k$boot, settings = n))
  for (i in which(n <= cap & !file.exists(file.path(dir, f)))) if (!file.copy(file.path(old, f[i]), file.path(dir, f[i]))) stop("could not copy ", f[i])
  todo <- which(n > cap); ex <- list(tune = TRUE, tune_rule = "shared", tune_args = list(max_settings = cap))
  go <- function(i) { r <- parallel::mclapply(i, function(j) run_cell(get_cell, k$setting[j], k$rep[j], "xgb", ex, k$boot[j], dir), mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE)
    bad <- vapply(r, function(z) is.null(z) || inherits(z, "try-error"), NA); if (any(bad)) stop("failed: ", paste(f[i][bad], vapply(r[bad], function(z) as.character(z)[1], ""), collapse = " | "))
    if (any(vapply(r, function(z) z$n_settings != cap, NA))) stop("a fit did not average ", cap, " settings"); invisible(r) }
  sec <- function(i) vapply(file.path(dir, f[i]), function(p) readRDS(p)$sec, 0, USE.NAMES = FALSE)
  if (length(todo)) {
    first <- todo[!duplicated(paste(k$setting, k$boot)[todo])]; go(first); m <- tapply(sec(first), k$boot[first], mean)   # one fit of every outcome, with and without SEs
    p <- sum(m[as.character(k$boot[todo])]) / 3600; cat(length(todo), "of", nrow(k), "fits to run, projection", round(p, 1), "core-hours, minutes per fit", paste(names(m), round(m / 60, 1)), "(TRUE = with SEs)\n")
    if (p > limit_hours) stop("projected ", round(p, 1), " core-hours, above the limit of ", limit_hours, ". STOP AND REPORT.")
    go(setdiff(todo, first))
    o8 <- vapply(O[todo], `[[`, 0, "sec"); o3 <- sec(todo); cat("Median minutes of the fits run again, 3 and then up to 8 settings\n"); print(round(rbind(three = tapply(o3, k$boot[todo], stats::median), eight = tapply(o8, k$boot[todo], stats::median)) / 60, 1))
    cat("Core-hours used", round(sum(o3) / 3600, 1), "\n")
  }
  list(new = lapply(file.path(dir, f), readRDS), old = O)
}
# The January 1 cells in the form that evaluate() expects of a saved run, with the bounds of the package's present rule.
cap3_saved <- function(old_cells) { E <- do.call(rbind, lapply(old_cells, `[[`, "e")); function(setting, rep) E[E$setting == setting & E$rep == rep, c("Domain", "Mean", "MSE", "Lower", "Upper", "sampled")] }
