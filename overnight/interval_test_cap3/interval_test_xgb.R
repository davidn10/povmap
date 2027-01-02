# Interval test of the shared tuning search on census truth. Rules are in CRITERIA_intervals.md. One core per cell.
# Version for xgb(): point fits leave out psu and ea_noise_var (used for intervals only), and the bounds are kept under both percentile rules.
# Load povmap 1.0.8.9071 (commit 720926f) first. Set OMP_NUM_THREADS=1 before R starts.
# get_cell(setting, rep) returns a list with
#   call    the arguments of the project's own final megb() (or xgb()) call for this replicate, as in the saved current run, with its bootstrap, B and noise
#           variance, but without tuning or tree settings (tune, tune_grid, gradient_params, n_bag, early_stopping, tune_bags, configs)
#   truth   census truth, a numeric vector named by municipality
# get_saved(setting, rep) returns the saved current run as a data.frame with Domain, Mean, MSE, Lower, Upper and sampled (TRUE or FALSE), on the scale of truth.
fields <- function(r) { i <- as.character(r$ind$Domain); k <- function(d, v) if (is.null(d)) NA_real_ else as.numeric(d[[v]])[match(i, as.character(d$Domain))]
  data.frame(Domain = i, Mean = as.numeric(r$ind$Mean), MSE = k(r$var, "Mean"), Lower = k(r$CI, "Lower"), Upper = k(r$CI, "Upper")) }
# what: "megb" or "xgb". extra: the tuning arguments of the chosen version, for example list(tune = TRUE, tune_rule = "shared")
run_cell <- function(get_cell, setting, rep, what, extra, boot, dir) {
  f <- file.path(dir, sprintf("%s_%s_%03d_%s.rds", what, gsub("[^A-Za-z0-9]", "_", setting), rep, if (boot) "boot" else "point")); if (file.exists(f)) return(readRDS(f))
  x <- get_cell(setting, rep); a <- x$call; own <- c("tune", "tune_grid", "gradient_params", "n_bag", "early_stopping", "tune_bags", "tune_rule", "tune_args", "configs")
  if (length(bad <- intersect(names(a), own))) stop("leave these out of call: ", paste(bad, collapse = ", "))
  if (!boot) { if (what == "megb") a[["mse"]] <- FALSE else { a[["bootstrap"]] <- FALSE; a <- a[setdiff(names(a), c("psu", "ea_noise_var", "bootstrap_method", "B", "sim_configs", "keep_replicates"))] } } else if (what == "xgb") a$keep_replicates <- TRUE
  if (what == "megb") a$tune_cores <- 1
  t0 <- proc.time()[["elapsed"]]; r <- suppressWarnings(suppressMessages(do.call(getExportedValue("povmap", what), c(a, extra)))); sec <- proc.time()[["elapsed"]] - t0
  e <- fields(r); e$Lower7 <- e$Upper7 <- NA_real_
  if (boot && what == "xgb") { if (!identical(r$bootstrap_method, "simulation")) stop("not simulation intervals: ", r$bootstrap_method); th <- r$replicates$estimate[match(e$Domain, as.character(r$replicates$domains)), , drop = FALSE]
    cl <- if (is.null(a$conf_level)) 0.95 else a$conf_level; q <- apply(th, 1, stats::quantile, probs = c((1 - cl) / 2, (1 + cl) / 2), names = FALSE); e$Lower7 <- q[1, ]; e$Upper7 <- q[2, ] }
  if (boot && anyNA(e$MSE)) stop("no MSE in ", setting, " ", rep)
  s <- unique(as.character(as.data.frame(a$smp_data)[[a$domains]])); tr <- unname(x$truth[e$Domain]); if (anyNA(tr)) stop("truth is missing for an area")
  tu <- if (what == "megb") r$megb_model$tune else r$tune
  o <- list(setting = setting, rep = rep, boot = boot, sec = sec, search_sec = tu$seconds, types = tu$types, n_settings = nrow(tu$configs), e = cbind(setting = setting, rep = rep, e, truth = tr, sampled = e$Domain %in% s))
  saveRDS(o, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); o
}
# Bootstrap cells on reps_boot, point estimates on the other reps. The first cell of every setting runs first, and the cost is then projected.
run_all <- function(get_cell, settings, reps, reps_boot, what, extra, dir, limit_hours, cores) {
  if (Sys.getenv("OMP_NUM_THREADS") != "1") stop("set OMP_NUM_THREADS=1 before R starts"); dir.create(dir, FALSE, TRUE)
  k <- rbind(expand.grid(setting = settings, rep = reps_boot, boot = TRUE, stringsAsFactors = FALSE), expand.grid(setting = settings, rep = setdiff(reps, reps_boot), boot = FALSE, stringsAsFactors = FALSE))
  go <- function(i) parallel::mclapply(i, function(j) run_cell(get_cell, k$setting[j], k$rep[j], what, extra, k$boot[j], dir), mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE)
  first <- c(which(k$boot)[seq_along(settings)], which(!k$boot)[seq_along(settings)]); first <- first[!is.na(first)]; out <- vector("list", nrow(k)); out[first] <- go(first)
  bad <- function(z) is.null(z) || inherits(z, "try-error"); if (any(b <- vapply(out[first], bad, NA))) stop("failed: ", paste(vapply(out[first][b], function(z) as.character(z)[1], ""), collapse = " | "))
  m <- tapply(vapply(out[first], `[[`, 0, "sec"), k$boot[first], mean); p <- sum(m[as.character(k$boot)]) / 3600; cat(what, "projection", round(p, 1), "core-hours, minutes per cell", paste(names(m), round(m / 60, 1)), "(TRUE = with SEs)\n")
  if (p > limit_hours) stop("projected ", round(p, 1), " core-hours, above the limit of ", limit_hours, ". STOP AND REPORT.")
  rest <- setdiff(seq_len(nrow(k)), first); if (length(rest)) out[rest] <- go(rest)
  if (any(b <- vapply(out, bad, NA))) stop("failed: ", paste(vapply(out[b], function(z) as.character(z)[1], ""), collapse = " | ")); out
}
score <- function(d) { m <- d$sampled; do.call(rbind, lapply(c(TRUE, FALSE), function(s) { z <- d[m == s, ]; w <- z$Upper - z$Lower
  data.frame(setting = z$setting[1], rep = z$rep[1], areas = if (s) "sampled" else "unsampled", coverage = 100 * mean(z$truth >= z$Lower & z$truth <= z$Upper), width = mean(w),
             score = mean(w + 40 * pmax(0, z$Lower - z$truth) + 40 * pmax(0, z$truth - z$Upper)), est = mean(z$MSE), act = mean((z$Mean - z$truth)^2)) })) }
# The new version against the saved one. all_reps: the replicates of the saved run, for the ceiling of the rank correlation.
# bounds: 6 if the saved bounds use quantile(type = 6) (povmap 1.0.8.9067 or later, or recomputed from saved draws), 7 if they use R's default rule (earlier builds).
evaluate <- function(cells, get_saved, all_reps, bounds, min_n = 8) {
  if (!bounds %in% 6:7) stop("bounds must be 6 or 7"); N <- do.call(rbind, lapply(cells, `[[`, "e")); if (bounds == 7) N[c("Lower", "Upper")] <- N[c("Lower7", "Upper7")]; key <- unique(N[c("setting", "rep")]); bootrep <- unique(do.call(rbind, lapply(cells[vapply(cells, `[[`, NA, "boot")], function(z) data.frame(setting = z$setting, rep = z$rep))))
  sv <- function(s, r, like) { g <- get_saved(s, r); i <- match(like$Domain, as.character(g$Domain)); if (anyNA(i)) stop("a saved area is missing"); cbind(like[c("setting", "rep", "Domain", "truth", "sampled")], g[i, c("Mean", "MSE", "Lower", "Upper")]) }
  C <- do.call(rbind, lapply(seq_len(nrow(key)), function(j) { l <- N[N$setting == key$setting[j] & N$rep == key$rep[j], ]; sv(key$setting[j], key$rep[j], l) }))
  inb <- function(d) paste(d$setting, d$rep) %in% paste(bootrep$setting, bootrep$rep); sp <- function(d) split(d, paste(d$setting, d$rep))
  a <- do.call(rbind, lapply(sp(N[inb(N), ]), score)); b <- do.call(rbind, lapply(sp(C[inb(C), ]), score)); M <- merge(a, b, by = c("setting", "rep", "areas"), suffixes = c(".new", ".cur"))
  tab <- do.call(rbind, lapply(split(M, paste(M$areas, M$setting)), function(z) data.frame(areas = z$areas[1], setting = z$setting[1], reps = nrow(z), cover_new = mean(z$coverage.new), cover_cur = mean(z$coverage.cur), se_diff = sd(z$coverage.new - z$coverage.cur) / sqrt(nrow(z)),
    width_pct = 100 * (mean(z$width.new) / mean(z$width.cur) - 1), score_pct = 100 * (mean(z$score.new) / mean(z$score.cur) - 1), ratio_new = mean(z$est.new) / mean(z$act.new), ratio_cur = mean(z$est.cur) / mean(z$act.cur))))
  # rank correlation of estimated (bootstrap replicates) and actual MSE (all replicates run), by status of the municipality in the replicate
  rk <- function(d, r, s, st, min_n) { z <- d[d$setting == s & d$sampled == st, ]; z <- z[z$rep %in% unique(z$rep), ]; w <- z$rep %in% bootrep$rep[bootrep$setting == s]; est <- tapply(z$MSE[w], z$Domain[w], mean); t <- split((z$Mean - z$truth)^2, paste0(z$Domain)); u <- split(z$rep, paste0(z$Domain))
    wt <- table(factor(r, levels = unique(z$rep))); act <- vapply(names(t), function(n) { q <- as.numeric(wt[as.character(u[[n]])]); q[is.na(q)] <- 0; if (sum(q) < min_n) NA_real_ else sum(q * t[[n]]) / sum(q) }, 0); i <- intersect(names(est), names(act)[!is.na(act)]); if (length(i) < 20) NA_real_ else cor(est[i], act[i], method = "spearman") }
  reps <- unique(key$rep); set.seed(1); B <- replicate(200, sample(reps, replace = TRUE), simplify = FALSE)
  co <- do.call(rbind, lapply(c(TRUE, FALSE), function(st) do.call(rbind, lapply(unique(N$setting), function(s) { n <- rk(N, reps, s, st, min_n); cc <- rk(C, reps, s, st, min_n); d <- vapply(B, function(r) rk(N, r, s, st, min_n) - rk(C, r, s, st, min_n), 0)
    oth <- setdiff(all_reps, reps); l0 <- N[N$setting == s, ]; l0 <- l0[!duplicated(l0$Domain), ]
    O <- do.call(rbind, lapply(oth, function(r) { g <- get_saved(s, r); k <- match(as.character(g$Domain), l0$Domain); data.frame(Domain = as.character(g$Domain), e2 = (g$Mean - l0$truth[k])^2, sampled = if (is.null(g$sampled)) NA else g$sampled) }))
    ce <- NA_real_; if (!is.null(O) && !anyNA(O$sampled)) { o <- O[O$sampled == st, ]; A <- tapply(o$e2, o$Domain, mean); z <- C[C$setting == s & C$sampled == st, ]; q <- tapply((z$Mean - z$truth)^2, z$Domain, mean); n1 <- table(z$Domain); q <- q[names(n1)[n1 >= min_n]]; i <- intersect(names(A), names(q)); if (length(i) >= 20) ce <- cor(A[i], q[i], method = "spearman") }
    data.frame(areas = if (st) "sampled" else "unsampled", setting = s, rank_new = n, rank_cur = cc, diff = n - cc, se = sd(d, na.rm = TRUE), ceiling = ce) })))) 
  avg <- function(t) do.call(rbind, lapply(split(t, t$areas), function(z) { o <- z[1, ]; o$setting <- "AVERAGE"; num <- setdiff(names(z), c("areas", "setting")); o[num] <- lapply(z[num], function(v) mean(v)); for (v in intersect(c("se", "se_diff"), num)) o[[v]] <- sqrt(sum(z[[v]]^2)) / nrow(z); o }))
  TA <- rbind(tab, avg(tab)); CA <- rbind(co, avg(co)); rd <- function(t) { i <- vapply(t, is.numeric, NA); t[i] <- round(t[i], 3); rownames(t) <- NULL; t }; options(width = 170); print(rd(TA), row.names = FALSE); print(rd(CA), row.names = FALSE)
  rule <- do.call(rbind, lapply(c("sampled", "unsampled"), function(g) { z <- TA[TA$areas == g & TA$setting == "AVERAGE", ]; i <- tab[tab$areas == g, ]; q <- CA[CA$areas == g & CA$setting == "AVERAGE", ]
    data.frame(areas = g, coverage = abs(z$cover_new - 95) - abs(z$cover_cur - 95) <= 1.5, interval_score = z$score_pct <= 2 && all(i$score_pct <= 5), mse_ratio = abs(z$ratio_new - 1) - abs(z$ratio_cur - 1) <= 0.10, rank_correlation = !(q$diff < -0.05 && abs(q$diff) > 2 * q$se)) }))
  cat("\nRule (TRUE = holds)\n"); print(rule, row.names = FALSE); invisible(list(table = TA, correlation = CA, rule = rule))
}
