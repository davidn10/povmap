# xgb() with at most 3 averaged settings against the January 1 interval test with up to 8. Rules are in CRITERIA_cap3.md.
# source("restat_interval_test.R") of January 1 first. old: the folder of that test, with its 40 files. dir: a new folder.
# One fit. A January 1 fit that averaged 3 or fewer settings is the same under both limits, so it is copied.
cap3_fit <- function(common, truth, sample_id, setting, old, dir, cap = 3) {
  n <- sprintf("shared_%s_%03d.rds", gsub("[^A-Za-z0-9]", "_", setting), sample_id); o <- file.path(old, n); f <- file.path(dir, n); dir.create(dir, FALSE, TRUE)
  if (normalizePath(old) == normalizePath(dir)) stop("dir must be a new folder")
  if (!file.exists(f) && readRDS(o)$n_settings <= cap) { if (!file.copy(o, f)) stop("could not copy ", n) }
  r <- run_shared(common, truth, sample_id, setting, dir, tune_args = list(max_settings = cap)); if (readRDS(f)$n_settings > cap) stop("more than ", cap, " settings"); r
}
# The January 1 fits to run again (more than 3 settings)
cap3_todo <- function(old, cap = 3) { f <- list.files(old, "^shared_.*rds$", full.names = TRUE); if (length(f) != 40) stop("expected 40 files"); z <- lapply(f, readRDS); d <- data.frame(setting = vapply(z, function(q) q$rows$setting[1], ""), sample = vapply(z, function(q) as.integer(q$rows$sample[1]), 1L), n_settings = vapply(z, function(q) as.integer(q$n_settings), 1L), minutes = vapply(z, function(q) q$rows$sec[1] / 60, 0)); print(table(d$setting, d$n_settings)); d[d$n_settings > cap, ] }
cap3_evaluate <- function(old, dir) { rd <- function(p) do.call(rbind, lapply(list.files(p, "^shared_.*rds$", full.names = TRUE), function(f) readRDS(f)$rows)); N <- rd(dir); O <- rd(old); if (nrow(N) != nrow(O)) stop("the two folders do not hold the same fits")
  m <- function(x) tapply(x$sec, paste(x$setting, x$sample), `[`, 1) / 60; a <- m(N); b <- m(O)[names(a)]; j <- a != b
  cat("Fits run again", sum(j), ", median minutes with 3 settings", round(stats::median(a[j]), 1), ", with up to 8", round(stats::median(b[j]), 1), ", core-hours", round(sum(a[j]) / 60, 1), "\n"); O$arm <- "new"; evaluate_restat(N, O) }
