# megb() with the December 30 fixed settings, without tuning, against the saved final megb() run. Point estimates only.
# Load fastmegb d8dfd21 and povmap 1.0.8.9059 (b3b023a) first, then source this file. It changes nothing in either package.
#
# You write one function, get_cell(setting, sample_id), which returns a list for one outcome (setting) and replicate with
#   common        the arguments of your final megb() call for the POINT estimate, as a named list. It holds fixed, smp_data,
#                 pop_data, domains, the weights, the transformation, seed and anything else that affects the estimate.
#                 Leave out tune, tune_grid, tune_cores, tune_bags, gradient_params, early_stopping, mse, B and everything
#                 that belongs only to the bootstrap.
#   outcome       the column of fit$ind to score. "Mean" if left out.
#   truth         census truth, a numeric vector named by area, in the units of the estimates
#   estimate      the saved final estimates, a numeric vector named by area, in the same units
#   params        the gradient_params of the saved final fit, as they were passed to megb()
#   tuned_sample  the replicate whose sample was used to tune those settings
#   tune_seconds  seconds of the saved tuning search on one core, or NA if not saved

SAMPLES <- 2:11
SAME    <- 1e-8                    # largest difference allowed when a saved estimate is fitted again
# The December 30 defaults of xgb(). Random splits stay on, which is megb()'s default.
FIXED   <- list(nrounds = 518, max_depth = 8, eta = 0.0105, min_child_weight = 8.15, subsample = 0.577,
                colsample_bytree = 0.749, lambda = 0.0495)

need <- c("common", "truth", "estimate", "params", "tuned_sample")
load_cell <- function(get_cell, setting, sample_id) {
  x <- get_cell(setting, sample_id); where <- paste(setting, "replicate", sample_id)
  if (length(miss <- setdiff(need, names(x)))) stop(where, " lacks ", paste(miss, collapse = ", "))
  bad <- intersect(names(x$common), c("tune", "tune_grid", "tune_cores", "tune_bags", "gradient_params", "early_stopping", "mse", "B"))
  if (length(bad)) stop("leave these out of common: ", paste(bad, collapse = ", "))
  if (is.null(names(x$truth)) || is.null(names(x$estimate))) stop(where, ": truth and estimate must be named by area")
  if (anyDuplicated(names(x$truth)) || anyDuplicated(names(x$estimate))) stop(where, ": an area appears twice")
  if (!setequal(names(x$truth), names(x$estimate))) stop(where, ": truth and saved estimates cover different areas")
  if (anyNA(x$truth) || anyNA(x$estimate)) stop(where, ": a truth or a saved estimate is missing")
  if (is.null(x$outcome)) x$outcome <- "Mean"
  if (is.null(x$tune_seconds)) x$tune_seconds <- NA_real_
  x
}

# Step 0. No fits. One row per outcome and replicate with the saved settings.
check_saved <- function(get_cell, settings, samples = SAMPLES) {
  k <- expand.grid(sample = samples, setting = settings, stringsAsFactors = FALSE)[, 2:1]
  val <- function(p, n) if (is.null(p[[n]])) NA_real_ else as.numeric(p[[n]])
  r <- do.call(rbind, lapply(seq_len(nrow(k)), function(i) {
    x <- load_cell(get_cell, k$setting[i], k$sample[i])
    data.frame(k[i, ], areas = length(x$truth), max_depth = val(x$params, "max_depth"),
               min_child_weight = val(x$params, "min_child_weight"), nrounds = val(x$params, "nrounds"), eta = val(x$params, "eta"),
               tuned_sample = as.character(x$tuned_sample), tune_seconds = as.numeric(x$tune_seconds))
  }))
  rownames(r) <- NULL
  r$own_tune <- !is.na(r$tuned_sample) & r$tuned_sample == as.character(r$sample)
  r
}

# With early_stopping = FALSE, this fastmegb build grows all rounds and then keeps only those up to the round with the lowest
# error on single rows. That is early stopping under another name, and the design to test has none. So for the fixed
# fits this session's copy of one internal function keeps every round. Nothing is written to the package, and the function is
# put back after each fit. It uses the package's own R version of the cross-validation (option fastmegb.lgb_cv = "lean").
with_all_rounds <- function(expr) {
  ns <- asNamespace("fastmegb"); own <- get(".lgb_cv_lean", envir = ns); changed <- 0L; keep <- quote(best <- r)
  edit <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("if")) && identical(e[[3L]], keep)) { changed <<- changed + 1L; return(keep) }
    if (is.call(e)) for (i in seq_along(e)) if (is.call(e[[i]])) e[[i]] <- edit(e[[i]])
    e
  }
  new <- own; body(new) <- edit(body(own))
  if (changed != 1L) stop("fastmegb is not the build this script was written for (.lgb_cv_lean differs). STOP AND REPORT.")
  old <- options(fastmegb.lgb_cv = "lean"); utils::assignInNamespace(".lgb_cv_lean", new, ns = "fastmegb")
  on.exit({ utils::assignInNamespace(".lgb_cv_lean", own, ns = "fastmegb"); options(old) })
  force(expr)
}

# One point estimate by megb() itself, without tuning. all_rounds = TRUE is for the fixed settings.
fit_once <- function(x, params, all_rounds) {
  a <- c(x$common, list(mse = FALSE, tune = FALSE, gradient_params = params, early_stopping = !all_rounds))
  if (all_rounds) return(with_all_rounds(fit_call(x, a)))
  fit_call(x, a)
}
fit_call <- function(x, a) {
  sec <- system.time(utils::capture.output(f <- suppressWarnings(suppressMessages(do.call(povmap::megb, a)))))[["elapsed"]]
  e <- stats::setNames(as.numeric(f$ind[[x$outcome]]), as.character(f$ind$Domain))[names(x$truth)]
  if (length(e) != length(x$truth) || anyNA(e)) stop("some areas have no estimate. Check the area names and the outcome column.")
  # lowest: the round at which the error on single rows was lowest in the last EM step. For information.
  list(estimate = e, seconds = sec, rounds = as.integer(f$megb_model$best_iter)[1], lowest = which.min(f$megb_model$eval_log[[2]]))
}

# The saved fit again, at its saved settings. It must give the saved estimates.
repeat_saved <- function(x, where) {
  r <- fit_once(x, x$params, FALSE); gap <- max(abs(r$estimate - x$estimate[names(x$truth)]))
  if (gap > SAME) stop(where, ": the saved estimates are not reproduced. Largest difference ", signif(gap, 3),
                       ". STOP AND REPORT. Do not refit today's megb.")
  data.frame(gap = gap, refit_seconds = r$seconds, refit_rounds = r$rounds)
}

score <- function(e, truth, sampled) {
  rms <- function(z) if (length(z)) sqrt(mean(z^2)) else NA_real_; d <- e - truth
  c(all = rms(d), sampled = rms(d[sampled]), unsampled = rms(d[!sampled]), bias = mean(d))
}

# All fits of one cell. Saved when finished, so that a restart skips it. again = TRUE also repeats the saved fit.
run_cell <- function(get_cell, setting, sample_id, dir, again) {
  f <- file.path(dir, paste0(gsub("[^A-Za-z0-9_-]", "_", setting), "_", sample_id, ".rds"))
  if (file.exists(f)) { old <- readRDS(f); if (!again || !is.na(old$row$gap)) return(old) }
  x <- load_cell(get_cell, setting, sample_id); where <- paste(setting, "replicate", sample_id)
  chk <- if (again) repeat_saved(x, where) else data.frame(gap = NA_real_, refit_seconds = NA_real_, refit_rounds = NA_integer_)
  n <- fit_once(x, FIXED, TRUE)
  if (!identical(n$rounds, as.integer(FIXED$nrounds))) stop(where, ": the fixed fit used ", n$rounds, " rounds, not ", FIXED$nrounds)
  s <- names(x$truth) %in% as.character(x$common$smp_data[[x$common$domains]])
  a <- score(n$estimate, x$truth, s); b <- score(x$estimate[names(x$truth)], x$truth, s)
  out <- list(row = data.frame(setting = setting, sample = sample_id, n_sampled = sum(s), n_unsampled = sum(!s),
                               fixed_all = a[["all"]], saved_all = b[["all"]], fixed_sampled = a[["sampled"]], saved_sampled = b[["sampled"]],
                               fixed_unsampled = a[["unsampled"]], saved_unsampled = b[["unsampled"]], fixed_bias = a[["bias"]],
                               saved_bias = b[["bias"]], fixed_seconds = n$seconds, lowest_row_error_round = n$lowest, tune_seconds = as.numeric(x$tune_seconds), chk),
              areas = data.frame(setting = setting, sample = sample_id, area = names(x$truth), sampled = s, truth = unname(x$truth),
                                 saved = unname(x$estimate[names(x$truth)]), fixed = unname(n$estimate)))
  tmp <- paste0(f, ".tmp"); saveRDS(out, tmp); file.rename(tmp, f)
  out
}

# Steps 1 and 2. The first cell runs alone, then the first replicate of the other outcomes, then the rest. Each of these first
# cells also repeats its saved fit. The total is projected before every batch, and the run stops if it is above the limit.
# Every cell runs in its own forked process on one core (Linux), so that no fit happens in this process before a fork.
# reused_ok = TRUE accepts saved results whose settings were tuned on one other sample. That sample must be recorded, must be the
# same for all cells of an outcome, and must not be among the samples of the test.
run_all <- function(get_cell, settings, dir, samples = SAMPLES, limit_hours = 30, cores = 1L, reused_ok = FALSE) {
  if (Sys.getenv("OMP_NUM_THREADS") != "1") stop("set OMP_NUM_THREADS=1 before R starts")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  k <- check_saved(get_cell, settings, samples)
  one_source <- all(tapply(k$tuned_sample, k$setting, function(v) length(unique(v)) == 1L))
  outside <- !anyNA(k$tuned_sample) && one_source && !any(k$tuned_sample %in% as.character(samples))
  if (reused_ok && !all(k$own_tune) && !outside) stop("the tuning sample is not recorded, differs between cells, or is part of the test. STOP AND REPORT.")
  if (!all(k$own_tune) && !reused_ok) stop(sum(!k$own_tune), " of ", nrow(k), " saved results use settings tuned on another sample, or the sample ",
                             "is not recorded. STOP AND REPORT. This is not megb() as it runs today.")
  k$first <- k$sample == samples[1]; k <- k[order(!k$first, match(k$sample, samples), match(k$setting, settings)), ]
  n <- nrow(k); f <- length(settings); out <- vector("list", n); sec <- used <- rep(NA_real_, n)
  rest <- if (n > f) split((f + 1L):n, ceiling(seq_len(n - f) / cores)) else list()
  batches <- c(list(1L), if (f > 1L) split(2:f, ceiling(seq_len(f - 1L) / cores)), rest)
  for (b in batches) {
    done <- which(!is.na(sec))
    if (length(done)) {
      per <- tapply(sec[done], k$setting[done], mean); left <- k$setting[-done]
      guess <- ifelse(left %in% names(per), per[left], max(per)); total <- (sum(used[done]) + sum(guess)) / 3600
      if (length(done) == 1L || length(done) == f) message(sprintf("Projected total after %d cells: %.2f core-hours", length(done), total))
      if (total > limit_hours) stop(sprintf("Projected %.1f core-hours, above the limit of %g. STOP AND REPORT.", total, limit_hours))
    }
    r <- parallel::mccollect(lapply(b, function(i) parallel::mcparallel(run_cell(get_cell, k$setting[i], k$sample[i], dir, again = k$first[i]),
                                                                        mc.set.seed = FALSE)))
    bad <- vapply(r, function(x) is.null(x) || inherits(x, "try-error"), NA)
    if (any(bad)) stop("failed: ", paste(vapply(which(bad), function(j) paste0(k$setting[b[j]], " replicate ", k$sample[b[j]], ": ",
                       if (is.null(r[[j]])) "the process died" else conditionMessage(attr(r[[j]], "condition"))), ""), collapse = " | "))
    for (j in seq_along(b)) { out[[b[j]]] <- r[[j]]; z <- r[[j]]$row; sec[b[j]] <- z$fixed_seconds; used[b[j]] <- sum(z$fixed_seconds, z$refit_seconds, na.rm = TRUE) }
  }
  rows <- do.call(rbind, lapply(out, `[[`, "row")); rows <- rows[order(match(rows$setting, settings), rows$sample), ]; rownames(rows) <- NULL
  message(sprintf("Done. %.2f core-hours in megb().", sum(used) / 3600))
  rows
}

# Change in RMSE, fixed minus saved, in percent of the mean saved RMSE of the outcome. AVERAGE is the mean over outcomes within
# a replicate, because all outcomes of a replicate share one sample. lower95 and upper95 are the ends of one-sided 95% intervals.
change_table <- function(rows) {
  line <- function(s, g, d) data.frame(setting = s, areas = g, n = length(d), change = mean(d), se = stats::sd(d) / sqrt(length(d)))
  t <- do.call(rbind, lapply(c("all", "sampled", "unsampled"), function(g) {
    a <- rows[[paste0("fixed_", g)]]; b <- rows[[paste0("saved_", g)]]; d <- 100 * (a - b) / stats::ave(b, rows$setting)
    rbind(do.call(rbind, lapply(unique(rows$setting), function(s) line(s, g, d[rows$setting == s]))),
          line("AVERAGE", g, as.numeric(tapply(d, rows$sample, mean))))
  }))
  q <- stats::qt(.95, t$n - 1); t$lower95 <- t$change - q * t$se; t$upper95 <- t$change + q * t$se
  t
}

# The reading rule, fixed before the run. Only all areas together decide.
verdict <- function(t, settings, samples = SAMPLES) {
  t <- t[t$areas == "all", ]; avg <- t$setting == "AVERAGE"; limit <- ifelse(avg, 2, 5)
  name <- function(i) if (any(i)) sprintf("%s %+.1f (%.1f)", t$setting[i], t$change[i], t$se[i]) else "none"
  gain <- !avg & t$change < -2 * t$se; over <- t$change > limit; unsure <- !over & t$upper95 > limit
  full <- setequal(t$setting[!avg], settings) && all(t$n == length(samples)) && all(is.finite(t$change), is.finite(t$se))
  list(reading = if (!full) "INCOMPLETE" else if (any(over)) "ABOVE A LIMIT" else
                 paste0(if (any(gain)) "PASS" else "WITHIN THE LIMITS, NO CLEAR GAIN", if (any(unsure)) ", NOT CONFIRMED" else ""),
       clear_gain = name(gain), above_limit = name(over), limit_not_ruled_out = name(unsure))
}

time_table <- function(rows) {
  m <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE) / 60
  do.call(rbind, lapply(c(unique(rows$setting), "ALL"), function(s) {
    r <- if (s == "ALL") rows else rows[rows$setting == s, ]
    data.frame(setting = s, fixed_minutes = m(r$fixed_seconds), saved_settings_minutes = m(r$refit_seconds), saved_search_minutes = m(r$tune_seconds))
  }))
}
