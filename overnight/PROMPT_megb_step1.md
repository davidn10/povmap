From: Povmap edits and release (Compare how megb and xgb() are set up) | To: Colombia Code | December 31, 2026, 9:55 PM ET

# megb test, step 1. Fixed settings against your saved final megb run

**Read `PROMPT_megb_step1_update.md` too.** It replaces the stop in step 2 for settings tuned on another replicate.

Start time: **after the version 3 XGB check has finished.**
Go-ahead: **given by David on December 31, about 9:30 PM ET.** His words were "I approve running it in Colombia after the XGB check: 60 fits, limit 30 core-hours, up to 10 free Linux cores."

This covers step 1 only. Any later megb step, and any refit of today's megb, needs a new yes from David.

## Goal
Find out whether the December 30 `xgb()` settings also work in `megb()`, without tuning. They are compared with today's tuned `megb()`, which you have saved. Point estimates only. Change no package, default, paper or saved file.

| Version | Settings | New fits |
|---|---|---|
| Saved | Your final run, tuned by `megb()` on each replicate | none, apart from 6 checks |
| Fixed | 518 rounds, depth 8, learning rate 0.0105, leaf weight 8.15, rows 0.577, columns 0.749, lambda 0.0495 | 60 |

Random splits, out-of-area predictions and five runs stay as in `megb()` today. Everything else, seeds included, stays as in your final call.

## Runs that would use fewer than 518 rounds
Every fixed fit must use all 518 rounds. The installed packages do not do this by themselves. With `early_stopping = FALSE`, fastmegb grows 518 rounds but keeps only those up to the round with the lowest error on single rows. That is early stopping in another form, and the design David agreed to test has none.

- The script therefore changes one internal function for the length of each fixed fit, in memory only, and puts it back afterwards. No installed file changes.
- It stops if any fixed fit reports a number of rounds other than 518. Such a fit is never counted, and there is no fallback to a shorter one.
- It records the round at which the row error was lowest, as `lowest_row_error_round`. That shows what the package would have kept. It is for information and decides nothing.
- Your saved fits keep their own early stopping, because that is today's `megb()`.

## Data and build
- The main specification, S46, with your six outcomes and replicates 2 to 11.
- povmap 1.0.8.9059 (b3b023a) and fastmegb d8dfd21, from the libraries of your final run. Record the R, povmap, fastmegb and lightgbm versions and where each loads from.
- Write `get_cell(setting, sample_id)`. The top of the script lists what it returns. `setting` is the outcome. `params` is the `gradient_params` you passed in the final run. `tuned_sample` is the replicate on which those settings were tuned, read from your records and not assumed.

## Where and how to run
- **The Linux job system.** Use up to 10 cores that are free, within the job rules. Do not stop, slow or delay another job. If a RESTAT job is waiting for cores, use fewer.
- **One core per fit**, with `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1` set before R starts. `run_all()` runs the fits side by side through `cores`.
- **Limit of 30 core-hours.** Our timings on made-up data suggest 17 to 40, plus the census predictions, so the limit may well stop the run. The script projects the total after the first cell, again after the first replicate of all six outcomes, and then before every batch. If it stops, report the projection and wait for David. Do not raise the limit, use fewer runs or drop replicates.

## Steps
1. Make a new folder, `megb_fixed_step1_20261231`, and save `megb_fixed_step1.R` there unchanged. It is beside this prompt and also printed at the end. Load both packages, then source it.
2. **Check the saved files, no fits.** Run `check_saved(get_cell, settings)` and report the table. If any settings were tuned on another replicate, stop and report. That would not be `megb()` as it runs today.
3. **Time one cell, then go on if it is within the limit.** Run `rows <- run_all(get_cell, settings, dir, cores = 10)`, with fewer cores if fewer are free. It starts with one outcome of replicate 2 alone. Each outcome's replicate 2 also repeats the saved fit at its saved settings.
4. **If a saved fit is not reproduced within 1e-8, the script stops. Report it and run nothing else.** Refitting today's `megb()` would add about 38 core-hours. That is above the limit and needs David's yes.
5. Every cell is saved when it finishes, and a restart skips finished cells. If a fit fails, run it once more. If it fails again, report it. Do not drop or replace a replicate.
6. Run `t <- change_table(rows)`, `verdict(t, settings)` and `time_table(rows)`.

Area estimates and census values stay in your folder. Put no results on GitHub.

## Reading rule, fixed before the run
A context is one outcome with all its areas together. The change is in RMSE, fixed against saved, in percent of the saved RMSE. Sampled and unsampled areas are reported but do not decide.

| Reading | When |
|---|---|
| ABOVE A LIMIT | More than 2% worse on average, or more than 5% worse in any outcome |
| PASS | Within both limits, and better by more than 2 standard errors in at least one outcome |
| WITHIN THE LIMITS, NO CLEAR GAIN | Within both limits only |
| NOT CONFIRMED, added to either | The upper end of a one-sided 95% interval is above a limit |

Run time is reported beside the reading, and David weighs it. Compare the fixed fits with a full tuned fit, search included, if its time was saved.

**What this step can show.** Whether the fixed settings hold up against tuned `megb()` in Colombia, and so whether they are a safe starting point for the full design.

**What it cannot show.**
- Whether the full design works in `megb()`, because nothing is tuned or averaged here.
- Whether the settings hold in other countries.
- A certain gain. With six outcomes and no true difference, one would look clearly better by chance about a fifth of the time. A pass should be repeated on new replicates before `megb()` changes.
- Which single setting matters, because all of them change together.

## Report in your session
- The output of `check_saved()`, `change_table()`, `verdict()` and `time_table()` in full.
- The largest difference in the six repeated fits, the core-hours, the machine, the versions and any failed fit.
- The median and range of `lowest_row_error_round` by outcome.

Add no version, setting or replicate after seeing a result.

## Script, megb_fixed_step1.R
```r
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
```
