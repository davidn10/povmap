# Interval test of xgb() with the shared tuning search in RESTAT. Rules are in CRITERIA_restat.md. One core per fit.
# Load povmap 1.0.8.9071 (commit 720926f) first. Set OMP_NUM_THREADS=1 before R starts.
# common, truth: as in the simulation check of December 30 (cov_field.R), for one setting and sample, with ea_noise_var.
# saved: the area rows of that check, arm "new" (setting, sample, arm, domain, sampled, truth, estimate, var, lower, upper, method, sec).
run_shared <- function(common, truth, sample_id, setting, dir, B = 100, tune_args = list()) {   # tune_args: the depths of the search, if they differ from those of the build
  f <- file.path(dir, sprintf("shared_%s_%03d.rds", gsub("[^A-Za-z0-9]", "_", setting), sample_id)); if (file.exists(f)) return(readRDS(f)$rows)
  if (Sys.getenv("OMP_NUM_THREADS") != "1") stop("set OMP_NUM_THREADS=1 before R starts"); dir.create(dir, FALSE, TRUE)
  own <- c("tune", "tune_rule", "tune_args", "configs", "n_bag", "bootstrap", "bootstrap_method", "B", "seed", "cpus", "gbm_engine", "nrounds", "max_depth", "eta")
  if (length(b <- intersect(names(common), own))) stop("leave these out of common: ", paste(b, collapse = ", "))
  t0 <- proc.time()[["elapsed"]]
  e <- suppressWarnings(suppressMessages(do.call(povmap::xgb, c(common, list(tune = TRUE, tune_rule = "shared", tune_args = tune_args, gbm_engine = "xgboost", bootstrap = TRUE, B = B, cpus = 1, conf_level = 0.95, seed = sample_id, keep_replicates = TRUE)))))
  sec <- proc.time()[["elapsed"]] - t0; if (!identical(e$bootstrap_method, "simulation")) stop("not simulation intervals: ", e$bootstrap_method)
  dom <- intersect(as.character(e$ind$Domain), names(truth)); k <- function(x, v = "Mean") x[[v]][match(dom, as.character(x$Domain))]
  th <- e$replicates$estimate[match(dom, as.character(e$replicates$domains)), , drop = FALSE]
  if (ncol(th) != B) stop("expected ", B, " draws"); q <- apply(th, 1, stats::quantile, probs = c(.025, .975), names = FALSE)   # R's default rule, as on December 30
  if (anyNA(q) || anyNA(k(e$var))) stop("missing draws in ", setting, " ", sample_id)
  r <- data.frame(setting = setting, sample = sample_id, arm = "shared", domain = dom, sampled = dom %in% as.character(common$smp_data[[common$domains]]), truth = unname(truth[dom]),
                  estimate = k(e$ind), var = k(e$var), lower = q[1, ], upper = q[2, ], lower6 = k(e$CI, "Lower"), upper6 = k(e$CI, "Upper"), method = e$bootstrap_method, sec = sec)
  saveRDS(list(rows = r, draws = th, search_sec = e$tune$seconds, n_settings = nrow(e$tune$configs), types = e$tune$types), paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); r
}
# shared: the rows of run_shared() bound together. In $table and $rule both versions use R's default percentile rule with 100 draws.
# Changes are shared minus saved. Standard errors are over samples within a setting, and combined over settings.
evaluate_restat <- function(shared, saved) {
  key <- c("setting", "sample", "domain"); S <- saved[saved$arm == "new", ]; S <- S[paste(S$setting, S$sample) %in% paste(shared$setting, shared$sample), ]
  m <- merge(shared, S[c(key, "sampled", "truth", "estimate", "var", "lower", "upper", "method")], by = key, suffixes = c(".n", ".c"))
  if (nrow(m) != nrow(shared) || nrow(S) != nrow(shared) || any(m$sampled.n != m$sampled.c) || max(abs(m$truth.n - m$truth.c)) > 1e-8 || any(m$method.c != "simulation")) stop("the saved rows do not match")
  is <- function(l, u, t) u - l + 40 * (pmax(l - t, 0) + pmax(t - u, 0)); cv <- function(l, u, t) 100 * (t >= l & t <= u); z <- stats::qnorm(.975)
  x <- with(m, data.frame(setting, sample, domain, sampled = sampled.n, cover_new = cv(lower.n, upper.n, truth.n), cover_cur = cv(lower.c, upper.c, truth.n), score_new = is(lower.n, upper.n, truth.n), score_cur = is(lower.c, upper.c, truth.n),
    width_new = upper.n - lower.n, width_cur = upper.c - lower.c, est_new = var.n, est_cur = var.c, act_new = (estimate.n - truth.n)^2, act_cur = (estimate.c - truth.n)^2, cover_type6 = cv(lower6, upper6, truth.n),
    se_cover_new = cv(estimate.n - z * sqrt(var.n), estimate.n + z * sqrt(var.n), truth.n), se_cover_cur = cv(estimate.c - z * sqrt(var.c), estimate.c + z * sqrt(var.c), truth.n)))
  v <- setdiff(names(x), c("setting", "sample", "domain", "sampled")); a <- stats::aggregate(x[v], x[c("setting", "sample", "sampled")], mean); se <- function(d) stats::sd(d) / sqrt(length(d))
  far <- function(q) abs(q - 95)
  # MSE ratio: distance from 1 of the ratio of means, with a jackknife standard error over samples
  rat <- function(g) { f <- function(h) abs(mean(h$est_new) / mean(h$act_new) - 1) - abs(mean(h$est_cur) / mean(h$act_cur) - 1); j <- vapply(seq_len(nrow(g)), function(i) f(g[-i, ]), 0); c(f(g), sqrt((nrow(g) - 1) * mean((j - mean(j))^2))) }
  one <- function(g) { d <- rat(g); sc <- 100 * (g$score_new - g$score_cur) / mean(g$score_cur)
    data.frame(areas = if (g$sampled[1]) "sampled" else "unsampled", setting = g$setting[1], samples = nrow(g), cover_new = mean(g$cover_new), cover_cur = mean(g$cover_cur), cover_diff = mean(g$cover_new - g$cover_cur), cover_se = se(g$cover_new - g$cover_cur),
      score_pct = mean(sc), score_se = se(sc), width_pct = 100 * (mean(g$width_new) / mean(g$width_cur) - 1), ratio_new = mean(g$est_new) / mean(g$act_new), ratio_cur = mean(g$est_cur) / mean(g$act_cur), ratio_far = d[1], ratio_far_se = d[2],
      cover_type6 = mean(g$cover_type6), se_cover_new = mean(g$se_cover_new), se_cover_cur = mean(g$se_cover_cur)) }
  T <- do.call(rbind, lapply(split(a, paste(!a$sampled, a$setting)), one))
  # rank correlation of estimated and actual MSE over areas, for areas with at least min_n samples in that status. Resampling the samples gives the standard error.
  rk <- function(d, s, min_n = 5) { n <- table(d$domain); rep <- d[rep(seq_len(nrow(d)), s[as.character(d$sample)]), ]; rep <- rep[rep$domain %in% names(n)[n >= min_n], ]; if (length(unique(rep$domain)) < 15) return(c(NA, NA))
    f <- function(e, t) stats::cor(tapply(rep[[e]], rep$domain, mean), tapply(rep[[t]], rep$domain, mean), method = "spearman"); c(f("est_new", "act_new"), f("est_cur", "act_cur")) }
  set.seed(1); ids <- as.character(sort(unique(x$sample))); W <- replicate(200, stats::setNames(as.numeric(table(factor(sample(ids, replace = TRUE), ids))), ids), simplify = FALSE); w1 <- stats::setNames(rep(1, length(ids)), ids)
  K <- do.call(rbind, lapply(split(x, paste(!x$sampled, x$setting)), function(d) { r <- rk(d, w1); b <- vapply(W, function(w) diff(rev(rk(d, w))), 0); data.frame(areas = if (d$sampled[1]) "sampled" else "unsampled", setting = d$setting[1], rank_new = r[1], rank_cur = r[2], diff = r[1] - r[2], se = stats::sd(b, na.rm = TRUE)) }))
  avg <- function(t) do.call(rbind, lapply(split(t, t$areas), function(g) { o <- g[1, ]; o$setting <- "AVERAGE"; n <- setdiff(names(g), c("areas", "setting", "samples")); o[n] <- lapply(n, function(i) if (grepl("^se$|_se$", i)) sqrt(sum(g[[i]]^2, na.rm = TRUE)) / sum(!is.na(g[[i]])) else mean(g[[i]], na.rm = TRUE)); o }))
  TA <- rbind(T, avg(T)); KA <- rbind(K, avg(K)); rd <- function(t) { i <- vapply(t, is.numeric, NA); t[i] <- round(t[i], 3); t }; options(width = 230); print(rd(TA), row.names = FALSE); print(rd(KA), row.names = FALSE)
  R <- do.call(rbind, lapply(c("sampled", "unsampled"), function(g) { A <- TA[TA$areas == g & TA$setting == "AVERAGE", ]; i <- T[T$areas == g, ]; k <- KA[KA$areas == g & KA$setting == "AVERAGE", ]; data.frame(areas = g, coverage = far(A$cover_new) - far(A$cover_cur) <= 1.5, interval_score = A$score_pct <= 2 && all(i$score_pct <= 5), mse_ratio = A$ratio_far <= 0.10,
      rank_correlation = if (is.na(k$diff)) NA else !(k$diff < -0.05 && abs(k$diff) > 2 * k$se)) }))
  cat("\nRule (TRUE = holds)\n"); print(R, row.names = FALSE); cat("\nMinutes per fit, median", round(stats::median(tapply(shared$sec, paste(shared$setting, shared$sample), `[`, 1)) / 60, 1), "\n"); invisible(list(table = TA, correlation = KA, rule = R))
}
