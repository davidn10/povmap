# Depth test: do xgb() and megb() need different tree depths? Rule in CRITERIA_depth.md. Based on country_rows_columns_trees.R. One core per cell. It changes nothing in the packages.
# Arm "xgbmixed": xgb() as chosen (all rows, 75% of covariates, normal search, faster final trees, 5 runs), with random settings of depth 1, 2, 3, 4 and 6. Compare xgbmixed_simple8 with the saved r100c75_simple8.
# Arm "xgbdeep": as xgb() chosen, with random settings of depth 6, 8 and 10 and 50 or 75 percent of the covariates per tree, all six combinations evenly. Compare xgbdeep_simple8 with the saved r100c75_simple8.
# Arm "megbsix": megb() as chosen, with random settings of depth 6 only. Compare megbsix_new3_simple with the saved megb_new3_simple.
# The fixed setting (depth 8) and the simple setting (depth 2) stay candidates in every arm. Point estimates only. Use the same builds, folders of inputs and get_cell() as in the saved arms.
# Load povmap (and fastmegb for megb()) first. Set OMP_NUM_THREADS=1 before R starts.
# get_cell(setting, sample) returns a list with
#   common   the arguments of the project's own xgb() or megb() call for the point estimate, without tree settings, seed, n_bag, bootstrap, tune or gbm_engine
#   truth    census truth, a numeric vector named by area
#   saved    a named list of saved estimates to compare with, each a numeric vector named by area (may be empty)
HP <- povmap:::.xgb_hp_names; SHARE <- c(.66, .4, .2); STEPS <- list(1, 2, 3:5, 6:10); FR <- c(.25, .5, .75, 1)
REF <- as.data.frame(lapply(lapply(formals(povmap::xgb_tune)[HP], eval), function(v) as.numeric(v[1])))
FIXED <- list(nround = 518, max_depth = 8, eta = .0105, min_child_weight = 8.15, subsample = .577, colsample_bytree = .749, lambda = .0495); REF[names(FIXED)] <- FIXED
SIMPLE <- REF; SIMPLE[c("max_depth", "min_child_weight", "eta", "nround", "lambda")] <- list(2, 10, .025, 600, 1)

# The 50 random settings, the fixed settings (51) and, in the new search, the simple setting (52).
candidates <- function(arm) {
  cand <- as.data.frame(lapply(lapply(formals(povmap::xgb_tune)[HP], eval), function(v) rep(v[1], 50))); b <- povmap:::.xgb_sample_bounds(povmap:::.XGB_DEFAULT_BOUNDS, 50); cand[names(b)] <- b
  cand$max_depth <- if (arm == "megb") rep_len(c(1, 2, 3, 4, 6), 50) else 6; if (arm == "xgbmixed") cand$max_depth <- rep_len(c(1, 2, 3, 4, 6), 50); if (arm == "xgbdeep") cand$max_depth <- rep_len(c(6, 8, 10), 50)
  if (arm == "xgb75") { cand$subsample <- cand$colsample_bytree <- .75; return(rbind(cand[HP], REF)) }
  cand <- rbind(cand[HP], REF, SIMPLE); if (arm == "xgbdeep") { cand$subsample <- 1; cand$colsample_bytree <- c(rep_len(c(.5, .75), 50), .75, .75); return(cand) }; if (arm == "xgbmixed") { cand$subsample <- 1; cand$colsample_bytree <- .75; return(cand) }; if (grepl("^megb", arm)) { cand$subsample <- cand$colsample_bytree <- 1; return(cand) }; cand$subsample <- as.numeric(sub("^r(\\d+)c.*", "\\1", arm)) / 100; cand$colsample_bytree <- as.numeric(sub(".*c(\\d+)$", "\\1", arm)) / 100; cand
}
# xgboost versions differ in whether the last round of iterationrange is included
LAST <- local({ set.seed(1); z <- matrix(rnorm(400), 200); f <- function(n) xgboost::xgb.train(list(nthread = 1), xgboost::xgb.DMatrix(z, label = z[, 1]), nrounds = n, verbose = 0); a <- f(1); b <- f(3)
  k <- vapply(0:1, function(j) isTRUE(all.equal(predict(b, z, iterationrange = c(1L, 1L + j)), predict(a, z), tolerance = 1e-6)), NA); if (sum(k) != 1) stop("iterationrange unclear"); which(k) - 1L })

search <- function(common, arm, seed) {
  s <- as.data.frame(common$smp_data); g <- function(n, default) if (is.null(common[[n]])) default else common[[n]]
  raw <- as.numeric(s[[all.vars(common$fixed[[2]])]]); dom <- as.character(s[[common$domains]]); X <- data.matrix(s[, all.vars(common$fixed[[3]]), drop = FALSE])
  y <- switch(g("transformation", "no"), no = raw, log = log(raw), arcsin = asin(sqrt(raw)), stop("transformation not covered"))
  w <- if (is.null(common$smp_weights)) rep(1, nrow(s)) else as.numeric(s[[common$smp_weights]]); het <- if (is.null(common$variance_y)) rep(1, nrow(s)) else as.numeric(s[[common$variance_y]])^-.5
  if (anyNA(y) || anyNA(w)) stop("missing outcome or weight in the sample")
  set.seed(seed); u <- unique(dom); fa <- sample(rep_len(1:10, length(u))); fold <- fa[match(dom, u)]; cand <- candidates(arm); N <- nrow(cand); KE <- 51:N
  sc <- cand; sc$eta <- pmin(1, 2 * sc$eta); sc$nround <- pmax(1, round(sc$nround / 2)); W <- as.numeric(tapply(w, dom, sum)[u]); nn <- as.numeric(table(dom)[u]); am <- function(v) rowsum(v * w, dom)[u, ] / W; lab <- am(y)
  E <- array(NA_real_, c(length(u), N, 4)); done <- matrix(FALSE, N, 10); D <- vector("list", 10); lgb <- arm %in% c("megb", "megbsix")
  fit <- function(i, k) { if (done[i, k]) return(); h <- fold == k; q <- fa == k
    if (is.null(D[[k]])) D[[k]] <<- if (lgb) lightgbm::lgb.Dataset(X[!h, , drop = FALSE], label = y[!h], weight = fastmegb:::.rescale_weights(w[!h], dom[!h]), params = list(max_bin = 64L, verbose = -1L, feature_pre_filter = FALSE, min_data_in_bin = 1L, num_threads = 1L), free_raw_data = FALSE) else
      xgboost::xgb.DMatrix(X[!h, , drop = FALSE], label = y[!h], weight = povmap:::.xgb_fit_weights(w[!h], dom[!h], g("rescale_weights", TRUE), het[!h]))
    b <- if (lgb) lightgbm::lgb.train(fastmegb:::.lgb_params(c(as.list(sc[i, setdiff(HP, c("nround", "colsample_bylevel"))]), list(nthread = 1, extra_trees = TRUE, max_bin = 64L)), seed), D[[k]], nrounds = sc$nround[i], verbose = -1L) else
      xgboost::xgb.train(c(as.list(sc[i, setdiff(HP, "nround")]), list(nthread = 1, seed = seed, max_bin = 64)), D[[k]], nrounds = sc$nround[i], verbose = 0)
    for (f in 1:4) { r <- max(1L, as.integer(round(FR[f] * sc$nround[i]))); v <- numeric(length(y)); v[h] <- if (lgb) predict(b, X[h, , drop = FALSE], num_iteration = r) else predict(b, X[h, , drop = FALSE], iterationrange = c(1L, LAST + r)); E[q, i, f] <<- (lab[q] - am(v)[q])^2 }
    done[i, k] <<- TRUE }
  al <- 1:50
  for (j in 1:4) { for (k in STEPS[[j]]) for (i in c(al, KE)) fit(i, k)
    if (j < 4) { q <- fa <= max(STEPS[[j]]); cc <- c(al, 51); m <- colSums(E[q, cc, 4, drop = FALSE] * nn[q]); al <- setdiff(cc[order(m)][seq_len(min(length(al), max(1L, round(SHARE[j] * 50))))], 51) } }
  list(cand = cand, final = sc, E = E, n = nn, fin = sort(c(al, KE)))
}
# The settings within one paired standard error of the best, best first
near <- function(E, cap) { m <- colMeans(E); b <- which.min(m); d <- E - E[, b]; k <- colMeans(d) <= apply(d, 2, sd) / sqrt(nrow(d)); k[b] <- TRUE; o <- order(m); utils::head(o[k[o]], cap) }

# fastmegb stops at the round with the lowest error on single rows, also with early_stopping = FALSE. This keeps every round, in this session only.
all_rounds <- function(expr) { ns <- asNamespace("fastmegb"); own <- get(".lgb_cv_lean", envir = ns); n <- 0L; keep <- quote(best <- r)
  edit <- function(e) { if (is.call(e) && identical(e[[1]], as.name("if")) && identical(e[[3]], keep)) { n <<- n + 1L; return(keep) }; if (is.call(e)) for (i in seq_along(e)) if (is.call(e[[i]])) e[[i]] <- edit(e[[i]]); e }
  new <- own; body(new) <- edit(body(own)); if (n != 1L) stop("this fastmegb build is not covered. STOP AND REPORT."); old <- options(fastmegb.lgb_cv = "lean"); utils::assignInNamespace(".lgb_cv_lean", new, ns = "fastmegb")
  on.exit({ utils::assignInNamespace(".lgb_cv_lean", own, ns = "fastmegb"); options(old) }); force(expr) }
quiet <- function(f, a) { utils::capture.output(r <- suppressWarnings(suppressMessages(do.call(f, a)))); r }
est_of <- function(r, dom) { e <- stats::setNames(as.numeric(r$ind$Mean), as.character(r$ind$Domain))[dom]; if (anyNA(e)) stop("an area has no estimate"); unname(e) }

# One search and the fits of every version. arm: "xgb" (new), "xgb75" (earlier candidate), "megb" (new), "megb_now" (today's megb(), tuned on this sample)
run_cell <- function(get_cell, setting, sample, arm, dir) {
  file <- file.path(dir, sprintf("%s_%s_%03d.rds", arm, gsub("[^A-Za-z0-9]", "_", setting), sample)); if (file.exists(file)) return(readRDS(file))
  x <- get_cell(setting, sample); cm <- x$common; dom <- names(x$truth); if (is.null(dom) || anyDuplicated(dom) || anyNA(x$truth)) stop("check truth in ", setting, " ", sample)
  bad <- intersect(names(cm), c("seed", "n_bag", "bootstrap", "tune", "tune_cores", "tune_grid", "gradient_params", "early_stopping", "mse", "gbm_engine", "configs", "area_pool")); if (length(bad)) stop("leave these out of common: ", paste(bad, collapse = ", "))
  clock <- function() proc.time()[["elapsed"]]; t0 <- clock(); V <- sec <- picks <- list(); ts <- 0
  if (arm == "megb_now") { V$megb_now <- est_of(quiet(povmap::megb, c(cm, list(mse = FALSE, tune = TRUE, tune_cores = 1, seed = sample))), dom); sec$megb_now <- clock() - t0 } else {
    z <- search(cm, arm, 1000L + sample); ts <- clock() - t0; wt <- z$n / mean(z$n); nF <- length(z$fin); sco <- apply(z$E[, z$fin, , drop = FALSE], 2:3, function(e) sum(e * z$n)); bf <- apply(sco, 1, which.min)
    E4 <- z$E[, z$fin, 4] * wt; Eb <- sapply(seq_len(nF), function(j) z$E[, z$fin[j], bf[j]] * wt); al <- seq_len(nF); nb <- al[z$fin != 52]; top <- function(E, S, cap) S[near(E[, S, drop = FALSE], cap)]
    P <- if (arm %in% c("xgbmixed", "xgbdeep")) list(simple8 = list(top(E4, al, 8), "4")) else if (arm == "megbsix") list(new3_simple = list(top(E4, al, 3), "4")) else if (grepl("^r\\d+c\\d+$", arm)) c(list(simple8 = list(top(E4, al, 8), "4"), simple3 = list(top(E4, al, 3), "4")), if (arm == "r75c75") list(simple8_normal = list(top(E4, al, 8), "n"))) else switch(arm, xgb75 = list(earlier = list(top(E4, al, 8), "n")), xgb = list(new8_simple = list(top(E4, al, 8), "4"), new8 = list(top(E4, nb, 8), "4"), new3_simple = list(top(E4, al, 3), "4"), new3 = list(top(E4, nb, 3), "4")),
                megb = list(new3_simple = list(top(E4, al, 3), "4"), new3 = list(top(E4, nb, 3), "4"), new3_rounds = list(top(Eb, al, 3), "b")))
    mem <- list(); one <- function(j, kind) { f <- if (kind == "b") bf[j] else 4; key <- paste(j, f, kind == "n"); if (!is.null(mem[[key]])) return(mem[[key]]); t1 <- clock(); p <- (if (kind == "n") z$cand else z$final)[z$fin[j], ]; names(p)[names(p) == "nround"] <- "nrounds"; p$nrounds <- max(1, round(FR[f] * p$nrounds))
      r <- if (arm %in% c("megb", "megbsix")) all_rounds(quiet(povmap::megb, c(cm, list(mse = FALSE, tune = FALSE, early_stopping = FALSE, n_bag = 1, seed = sample, gradient_params = as.list(p[setdiff(names(p), "colsample_bylevel")]))))) else
        quiet(povmap::xgb, c(cm, list(configs = p, gbm_engine = "xgboost", n_bag = if (kind == "n" || arm %in% c("xgbmixed", "xgbdeep") || (grepl("^r\\d", arm) && arm != "r100c100")) 5 else 1, bootstrap = FALSE, area_pool = "in_sample", seed = sample)))
      if (arm %in% c("megb", "megbsix") && r$megb_model$best_iter[1] != p$nrounds) stop("megb() did not keep all rounds"); mem[[key]] <<- list(e = est_of(r, dom), s = clock() - t1); mem[[key]] }
    for (v in names(P)) { r <- lapply(P[[v]][[1]], one, kind = P[[v]][[2]]); V[[v]] <- rowMeans(sapply(r, `[[`, "e")); sec[[v]] <- sum(sapply(r, `[[`, "s")); picks[[v]] <- z$fin[P[[v]][[1]]] } }
  names(V) <- paste0(if (arm == "megb_now") "" else paste0(sub("^xgb75$", "xgb", arm), "_"), names(V)); names(sec) <- names(V)
  for (n in names(x$saved)) V[[paste0("saved_", n)]] <- unname(x$saved[[n]][dom]); if (anyNA(unlist(V))) stop("a saved estimate is missing in ", setting, " ", sample)
  sp <- dom %in% as.character(as.data.frame(cm$smp_data)[[cm$domains]]); rms <- function(v) if (length(v)) sqrt(mean(v^2)) else NA_real_
  rows <- do.call(rbind, lapply(names(V), function(n) { e <- V[[n]] - unname(x$truth); data.frame(setting = setting, sample = sample, version = n, all = rms(e), sampled = rms(e[sp]), unsampled = rms(e[!sp]), search_sec = if (is.null(sec[[n]])) NA else ts, fit_sec = if (is.null(sec[[n]])) NA else sec[[n]]) }))
  out <- list(rows = rows, picks = picks, areas = data.frame(domain = dom, sampled = sp, truth = unname(x$truth), V, check.names = FALSE), sec = clock() - t0); saveRDS(out, paste0(file, ".tmp")); file.rename(paste0(file, ".tmp"), file); out
}
# All cells of one arm. The first cell of every setting runs first, and the total is then projected. It stops above limit_hours.
run_arm_all <- function(get_cell, settings, samples, arm, dir, limit_hours, cores = 1L) {
  if (Sys.getenv("OMP_NUM_THREADS") != "1") stop("set OMP_NUM_THREADS=1 before R starts"); dir.create(dir, FALSE, TRUE); k <- expand.grid(setting = settings, sample = samples, stringsAsFactors = FALSE); n1 <- length(settings); out <- vector("list", nrow(k)); rest <- setdiff(seq_len(nrow(k)), seq_len(n1))
  for (b in c(list(1L), if (n1 > 1) split(2:n1, ceiling(seq_len(n1 - 1) / cores)), if (length(rest)) split(rest, ceiling(seq_along(rest) / cores)))) {
    done <- !vapply(out, is.null, NA); if (any(done)) { t <- vapply(out[done], `[[`, 0, "sec"); m <- tapply(t, k$setting[done], mean)[k$setting[!done]]; m[is.na(m)] <- max(t); p <- (sum(t) + sum(m)) / 3600; if (sum(done) %in% c(1, n1)) cat(arm, "projection", round(p, 1), "core-hours\n"); if (p > limit_hours) stop("projected ", round(p, 1), " core-hours, above the limit of ", limit_hours, ". STOP AND REPORT.") }
    r <- if (cores > 1) parallel::mclapply(b, function(i) run_cell(get_cell, k$setting[i], k$sample[i], arm, dir), mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE) else lapply(b, function(i) run_cell(get_cell, k$setting[i], k$sample[i], arm, dir))
    f <- vapply(r, function(z) is.null(z) || inherits(z, "try-error"), NA); if (any(f)) stop("failed: ", paste(vapply(r[f], function(z) as.character(z)[1], ""), collapse = " | ")); out[b] <- r }
  do.call(rbind, lapply(out, `[[`, "rows"))
}
# Change in RMSE of version against base, in percent of the base's mean RMSE in the setting. AVERAGE is the simple mean over settings. rows may hold several arms.
compare <- function(rows, version, base) {
  rows <- rows[!duplicated(rows[c("setting", "sample", "version")]), ]; a <- rows[rows$version == version, ]; b <- rows[rows$version == base, ]; m <- merge(a, b, by = c("setting", "sample")); if (!nrow(m)) stop("no common samples")
  do.call(rbind, lapply(c("all", "sampled", "unsampled"), function(g) { u <- m[[paste0(g, ".x")]]; v <- m[[paste0(g, ".y")]]; d <- 100 * (u - v) / stats::ave(v, m$setting); s <- split(d, m$setting); q <- data.frame(setting = names(s), n = lengths(s), change = vapply(s, mean, 0), se = vapply(s, function(z) stats::sd(z) / sqrt(length(z)), 0))
    q <- rbind(q, data.frame(setting = "AVERAGE", n = min(q$n), change = mean(q$change), se = sqrt(sum(q$se^2)) / nrow(q))); q$limit_broken <- q$change > ifelse(q$setting == "AVERAGE", 2, 5); cbind(version = version, base = base, areas = g, q, row.names = NULL) }))
}
# Adds saved RMSEs of earlier runs (columns setting, sample, version, all, sampled, unsampled) as versions "saved_<version>", for the cells in rows. If get_cell() also gave a saved
# estimate of the same version, its RMSE must agree within 1e-6, otherwise the truth, the areas or the samples do not belong together.
add_saved <- function(rows, E) { E$version <- paste0("saved_", E$version); E <- E[paste(E$setting, E$sample) %in% paste(rows$setting, rows$sample), ]
  m <- merge(rows, E, by = c("setting", "sample", "version")); if (nrow(m) && max(abs(m$all.x / m$all.y - 1)) > 1e-6) stop("a saved estimate and a saved RMSE disagree. STOP AND REPORT.")
  E <- E[!paste(E$setting, E$sample, E$version) %in% paste(rows$setting, rows$sample, rows$version), ]; if (!nrow(E)) return(rows); E$search_sec <- E$fit_sec <- NA_real_; rbind(rows, E[names(rows)]) }
# Everything to report. Every new version against every base, and the median and total time of each arm.
report <- function(rows, bases) { rows <- rows[!duplicated(rows[c("setting", "sample", "version")]), ]; v <- unique(rows$version); v <- v[!grepl("^saved_", v)]; p <- expand.grid(version = v, base = bases, stringsAsFactors = FALSE); p <- p[p$version != p$base, ]
  t <- do.call(rbind, Map(function(a, b) compare(rows, a, b), p$version, p$base)); num <- c("change", "se"); t[num] <- round(t[num], 2); rownames(t) <- NULL; r <- rows[!is.na(rows$fit_sec), ]
  s <- do.call(rbind, lapply(split(r, r$version), function(z) data.frame(version = z$version[1], cells = nrow(z), median_search_min = round(stats::median(z$search_sec) / 60, 2), median_fit_min = round(stats::median(z$fit_sec) / 60, 2)))); rownames(s) <- NULL
  options(width = 160, max.print = 1e5); print(t, row.names = FALSE); print(s, row.names = FALSE); invisible(list(changes = t, times = s)) }
# Effect of sampling rows and of sampling covariates, each averaged over the two levels of the other, in percent of the mean RMSE without sampling. Negative means that sampling helps.
# rows must also hold xgb_new8_simple of the first test, with the same settings and samples.
effects <- function(rows) { rows <- rows[!duplicated(rows[c("setting", "sample", "version")]), ]; v <- c(a = "xgb_new8_simple", r = "r75c100_simple8", c = "r100c75_simple8", b = "r75c75_simple8"); o <- NULL
  for (g in c("all", "sampled", "unsampled")) { m <- Reduce(function(x, y) merge(x, y, by = c("setting", "sample")), lapply(names(v), function(n) stats::setNames(rows[rows$version == v[[n]], c("setting", "sample", g)], c("setting", "sample", n)))); if (!nrow(m)) stop("no common samples"); z <- 100 / stats::ave(m$a, m$setting)
    for (e in c("rows", "covariates")) { d <- z * if (e == "rows") (m$r - m$a + m$b - m$c) / 2 else (m$c - m$a + m$b - m$r) / 2; s <- split(d, m$setting); q <- data.frame(setting = names(s), n = lengths(s), change = vapply(s, mean, 0), se = vapply(s, function(x) stats::sd(x) / sqrt(length(x)), 0))
      q <- rbind(q, data.frame(setting = "AVERAGE", n = min(q$n), change = mean(q$change), se = sqrt(sum(q$se^2)) / nrow(q))); q[3:4] <- round(q[3:4], 2); o <- rbind(o, cbind(sampling_75_of = e, areas = g, q, row.names = NULL)) } }
  print(o, row.names = FALSE); invisible(o) }
