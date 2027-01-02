# Internal: simulation-based uncertainty for xgb() (bootstrap_method = "simulation", opt-in, 17 Dec 2026).
#
# The xgb() analogue of megb(uncertainty = "simulation") (R/megb_sim.R). The residual bootstrap draws residuals
# into the census predictions. The simulation instead draws the area means themselves, given the sample, with the
# model and the variance components drawn too. Each replication r
#
#  1. draws the fixed part. The sample's PSUs (rows without psu) are resampled with replacement within each area,
#     and the leaf values of every booster are refreshed on the resample with xgboost's "refresh" updater (the
#     trees keep their shapes). A sampled area's fixed part comes from the fold booster that held its area out,
#     so that it carries none of the area's own effect. An unsampled area's comes from the point fit's boosters
#     (the first booster only when n_bag > 1, since 1.0.8.9031: bagging applies to the point estimate). Each draw is the point prediction plus (refresh on the resample minus refresh on the
#     original sample), so a refresh that merely recomputes the leaves on all rows adds no shift.
#  2. draws the variance components on a resample of whole sampled areas, by maximum likelihood, from the
#     out-of-fold residuals under the drawn fixed part. With ea_noise_var the model is that of the J3 bootstrap,
#     Var(e_j) = sigma_a^2 + s_j^2 (R/megb_ea_term.R). Without it, Var(e_j) = sigma_e^2 / w_j and there is no EA
#     term.
#  3. draws the area effects. A sampled area's u_d is drawn given its out-of-fold residuals. An unsampled area's
#     is drawn from N(0, sigma_u^2).
#  4. draws the EA errors (with ea_noise_var only). Every census cell gets a_j ~ N(0, sigma_a^2). A sampled cell is
#     drawn given its own residual, a_j | u_d ~ N(lambda_j (r_j - mu - u_d), lambda_j s_j^2), lambda_j =
#     sigma_a^2 / (sigma_a^2 + s_j^2).
#
# Steps 1, 3 and 4 above describe the conditional draws (sim_condition = TRUE). The default since 1.0.8.9029 is
# unconditional (sim_condition = FALSE). Every domain is then drawn like an unsampled one. Its fixed part comes from
# the point fit's boosters, and u_d and a_j are drawn from N(0, sigma_u^2) and N(0, sigma_a^2) without using the
# domain's residuals. The fold boosters still give the out-of-fold residuals for step 2. Unsampled domains get the
# same draws under both settings, because the random numbers are taken in the same order.
#
# Averaged settings (configs with more than one row, since 1.0.8.9068). The model part is then the predictor behind the
# point estimate, the weighted average of the configurations' predictions on the model scale. The fold assignment is
# shared, every configuration has its own fold boosters, and the out-of-fold residuals are those of the averaged
# out-of-fold prediction, so that the variance components describe the errors of the average and not those of one
# configuration. For each draw either every configuration's boosters are refreshed on the draw's resample and the
# shifts averaged (sim_configs = "all"), or only those of one configuration, drawn with its weight, whose shift stands
# in for the average (sim_configs = "one"). The centre of the draws is the average under both. One configuration takes
# the same steps, in the same order and with the same random numbers, as before.
#
# The area mean is the population-weighted mean over its cells of the fixed part + u_d + a_j, back-transformed
# cell by cell for "arcsin". The point estimate is xgb()'s. The reported variance is the mean squared deviation of
# the draws from it, and the interval is the draws' percentile interval (quantile type 6, see R/xgb.R).

.xgb_check_sim <- function(bootstrap_type, benchmark, transformation, interval_scale, boot_estimates,
                           area_pool, sub_pool, area_deflate, sub_deflate, pool_tune, explicit_pools, gb) {
  bad <- function(...) stop("bootstrap_method = \"simulation\" ", ..., call. = FALSE)
  if (bootstrap_type != "residual") bad("replaces the residual bootstrap: leave bootstrap_type = \"residual\".")
  if (!is.null(benchmark)) bad("has no benchmarking yet. Leave benchmark NULL.")
  if (!transformation %in% c("no", "arcsin")) bad("is implemented for transformation \"no\" and \"arcsin\".")
  if (interval_scale != "natural") bad("forms its own interval. Leave interval_scale at \"natural\".")
  if (isTRUE(boot_estimates)) bad("keeps xgb()'s point estimate. Leave boot_estimates FALSE.")
  if ((explicit_pools[["area_pool"]] && area_pool != "in_sample") || (explicit_pools[["sub_pool"]] && sub_pool != "in_sample") ||
      isTRUE(area_deflate) || isTRUE(sub_deflate) || !is.null(pool_tune))
    bad("uses no residual pools. Leave area_pool, sub_pool, area_deflate, sub_deflate and pool_tune unset.")
  if (gb$engine != "xgboost" || !is.null(gb$early_stopping_rounds))
    bad("refreshes xgboost leaves with a fixed number of rounds: use gbm_engine = \"xgboost\" and early_stopping_rounds = NULL.")
  invisible(TRUE)
}

# Leaf refresh of one xgboost booster on rows `rows` with weights w (zero weights allowed). Returns the booster.
.xgb_refresh <- function(bst, X, y, w, params, nrounds) {
  p <- params
  p$subsample <- NULL; p$colsample_bytree <- NULL; p$colsample_bylevel <- NULL; p$colsample_bynode <- NULL
  p$tree_method <- NULL
  ## min_child_weight = 0: the trees keep their shapes. xgboost before 3.4 would otherwise set a leaf to zero when its
  ## resampled weight falls below min_child_weight, which adds noise to the draws.
  p <- utils::modifyList(p, list(process_type = "update", updater = "refresh", refresh_leaf = TRUE, min_child_weight = 0,
                                 verbosity = 0, nthread = 1))
  xgboost::xgb.train(params = p, data = xgboost::xgb.DMatrix(X, label = y, weight = w, nthread = 1), nrounds = nrounds,
                     xgb_model = bst, verbose = 0)
}

# With averaged settings the refresh runs in compiled code (src/leaf_refresh.cpp) instead of xgboost, because up to eight
# configurations of thousands of rounds each would take hours. The leaf each row falls into never changes, so it is
# stored once per booster (.xgb_leaf_cache) and only the leaf values are recomputed, by xgboost's own formula. The
# predictions agree with xgboost's to about single precision. A booster whose settings the formula does not cover, whose
# refresh differs from xgboost's in two checks, or whose positions do not fit in the memory limit
# (options(povmap.xgb_sim_cache_mb = 1000), per worker) is refreshed by xgboost. A single configuration always is, so
# its results do not depend on the compiled code, unless the shared tuning search chose it (`compiled` in .xgb_sim_setup).
.xgb_leaf_cache <- function(bst, X, Xp, y, w, params, nrounds, budget) {
  ok <- c("max_depth", "colsample_bytree", "colsample_bylevel", "colsample_bynode", "subsample", "min_child_weight", "eta",
          "gamma", "max_delta_step", "lambda", "alpha", "nthread", "seed", "verbosity", "tree_method", "max_bin")
  n <- c(nrow(X), vapply(Xp, nrow, 1L))
  if (length(setdiff(names(params), ok)) || sum(n) * nrounds > budget) return(NULL)
  base <- tryCatch(suppressWarnings(as.numeric(gsub("[][]", "", xgboost::xgb.config(bst)$learner$learner_model_param$base_score))),
                   error = function(e) NA_real_)
  if (length(base) != 1L || !is.finite(base)) return(NULL)
  ## positions, in blocks of rows to limit the memory of the double matrices predict() returns
  mats <- c(list(X), Xp)
  top <- 0
  get_leaf <- function(M, bytes) {
    st <- seq(1L, nrow(M), by = 5000L)
    parts <- lapply(st, function(a) {
      L <- stats::predict(bst, M[a:min(a + 4999L, nrow(M)), , drop = FALSE], predleaf = TRUE)
      if (is.null(dim(L)) || ncol(L) != nrounds) return(NULL)
      top <<- max(top, L)
      if (max(L) >= 256^bytes) return(NULL)
      storage.mode(L) <- "double"
      r <- leaf_pack_cpp(L, bytes); dim(r) <- c(bytes * nrow(L), nrounds); r
    })
    if (any(vapply(parts, is.null, TRUE))) return(NULL)
    r <- if (length(parts) == 1L) parts[[1L]] else do.call(rbind, parts)
    dim(r) <- NULL; r
  }
  leaf <- NULL
  for (bytes in 1:2) {
    if (bytes * sum(n) * nrounds > budget) return(NULL)
    leaf <- lapply(mats, get_leaf, bytes = bytes)
    if (!any(vapply(leaf, is.null, TRUE))) break
    leaf <- NULL
    if (top < 256 || top >= 65536) break
  }
  if (is.null(leaf)) return(NULL)
  hp <- function(h, d) if (is.null(params[[h]])) d else as.numeric(params[[h]])
  list(leaf = leaf[[1L]], pred = leaf[-1L], npred = as.numeric(n[-1L]), bytes = bytes, nt = as.integer(nrounds),
       nn = as.integer(top + 1), base = base, eta = hp("eta", 0.3), lambda = hp("lambda", 1), alpha = hp("alpha", 0), mds = hp("max_delta_step", 0))
}

# Predictions for the matrices in the list Xp (not evaluated when `cache` is given) after a leaf refresh with weights w.
.xgb_refresh_pred <- function(cache, bst, X, y, w, params, nrounds, Xp) {
  if (!is.null(cache))
    return(leaf_refresh_cpp(cache$leaf, cache$bytes, cache$nt, cache$nn, y, w, cache$base, cache$eta, cache$lambda,
                            cache$alpha, cache$mds, cache$pred, cache$npred))
  rb <- .xgb_refresh(bst, X, y, w, params, nrounds)
  lapply(Xp, function(M) stats::predict(rb, M))
}

# The cache of one booster (NULL where xgboost has to do the refresh) and its predictions after a refresh on all rows.
# The compiled refresh is compared with xgboost's on all rows and on two thirds of them. The second check empties or
# thins leaves, as the resamples do.
.xgb_refresh_ref <- function(bst, X, y, w, params, nrounds, Xp, budget) {
  ref <- .xgb_refresh_pred(NULL, bst, X, y, w, params, nrounds, Xp)
  cache <- if (budget > 0) .xgb_leaf_cache(bst, X, Xp, y, w, params, nrounds, budget)
  if (!is.null(cache)) {
    w1 <- w * (seq_along(w) %% 3L != 0L)
    same <- function(w, p) isTRUE(max(abs(unlist(.xgb_refresh_pred(cache, y = y, w = w)) - unlist(p))) <= 1e-4 * stats::sd(y))
    if (same(w, ref) && same(w1, .xgb_refresh_pred(NULL, bst, X, y, w1, params, nrounds, Xp)))
      ref <- .xgb_refresh_pred(cache, y = y, w = w) else cache <- NULL
  }
  list(cache = cache, ref = ref, size = if (is.null(cache)) 0 else length(cache$leaf) + sum(lengths(cache$pred)))
}

# Setup, once per fit. models: a list with one element per configuration, each a list of booster (the point fit's
# first xgboost booster), params, nrounds and weight (the weights sum to 1). X_smp, y_t, w_train:
# the training rows, transformed outcome and training weights of the point fit. dom_smp, cell_smp: each row's
# domain and census cell. X_pop, dom_pop, cell_pop, pw_pop: the census cells. hat_pop: the point fit's
# cell predictions on the model scale, averaged over bags and configurations. s2: per-row EA noise variance or NULL. psu: per-row PSU id or NULL.
# condition: TRUE draws sampled domains given their residuals, FALSE (the default of xgb()) draws them like unsampled
# domains.
.xgb_sim_setup <- function(models, X_smp, y_t, w_train, w_dom, dom_smp, cell_smp,
                           X_pop, dom_pop, cell_pop, pw_pop, hat_pop, transformation, folds, s2, psu, domains_out,
                           condition = FALSE, compiled = length(models) > 1L) {
  condition <- isTRUE(condition)
  X_smp <- as.matrix(X_smp); storage.mode(X_smp) <- "double"
  X_pop <- as.matrix(X_pop); storage.mode(X_pop) <- "double"
  n <- nrow(X_smp)
  dom_smp <- as.character(dom_smp); dom_pop <- as.character(dom_pop)
  sampled <- unique(dom_smp)
  ## fold boosters: domain folds, one booster per fold on the other folds' rows
  K <- as.integer(folds)
  ug <- sampled
  if (length(ug) < 2L) stop("bootstrap_method = \"simulation\" needs at least 2 sampled domains.", call. = FALSE)
  K <- min(K, length(ug))
  fd <- sample(rep_len(seq_len(K), length(ug)))
  fold_of_dom <- stats::setNames(fd, ug)
  fold_row <- as.integer(fold_of_dom[dom_smp])
  pop_samp <- dom_pop %in% sampled
  fold_pop <- ifelse(pop_samp, as.integer(fold_of_dom[dom_pop]), NA_integer_)
  ## cells drawn from the point fit's boosters: the unsampled cells, or all cells when the draws are unconditional
  up <- if (condition) which(!pop_samp) else seq_len(nrow(X_pop))
  ## each configuration's fold boosters, their point predictions (held-out rows and held-out cells) and the refresh of
  ## all its boosters on all rows. Every configuration starts from the same random-number state, as in the point fit.
  rng <- get(".Random.seed", envir = globalenv())
  budget <- if (compiled) getOption("povmap.xgb_sim_cache_mb", 1000) * 2^20 else 0
  models <- lapply(models, function(m) {
    assign(".Random.seed", rng, envir = globalenv())
    p1 <- m$params; p1$nthread <- 1
    m$fold_bst <- lapply(seq_len(K), function(k) {
      tr <- fold_row != k
      xgboost::xgb.train(params = p1, data = xgboost::xgb.DMatrix(X_smp[tr, , drop = FALSE], label = y_t[tr], weight = w_train[tr]),
                         nrounds = m$nrounds, verbose = 0)
    })
    m$oof0 <- m$ref_oof <- numeric(n); m$popf0 <- m$ref_pop <- rep(NA_real_, nrow(X_pop))
    m$fold_cache <- vector("list", K)
    for (k in seq_len(K)) {
      tr <- fold_row != k; ho <- which(fold_row == k); hp <- if (condition) which(fold_pop == k) else integer(0)
      Xp <- c(list(X_smp[ho, , drop = FALSE]), if (length(hp)) list(X_pop[hp, , drop = FALSE]))
      m$oof0[ho] <- stats::predict(m$fold_bst[[k]], Xp[[1L]])
      if (length(hp)) m$popf0[hp] <- stats::predict(m$fold_bst[[k]], Xp[[2L]])
      r <- .xgb_refresh_ref(m$fold_bst[[k]], X_smp[tr, , drop = FALSE], y_t[tr], w_train[tr], m$params, m$nrounds, Xp, budget)
      budget <<- budget - r$size
      m$ref_oof[ho] <- r$ref[[1L]]
      if (length(hp)) m$ref_pop[hp] <- r$ref[[2L]]
      if (!is.null(r$cache)) m$fold_cache[[k]] <- r$cache
    }
    m
  })
  ## the point fit's boosters come after all fold boosters, because their positions take the most memory
  models <- lapply(models, function(m) {
    m$ref_full <- numeric(0)
    if (length(up)) {
      r <- .xgb_refresh_ref(m$booster, X_smp, y_t, w_train, m$params, m$nrounds, list(X_pop[up, , drop = FALSE]), budget)
      budget <<- budget - r$size
      m$ref_full <- r$ref[[1L]]; m$cache <- r$cache
    }
    m
  })
  wts <- vapply(models, `[[`, 0, "weight")
  oof0 <- .xgb_sim_avg(models, "oof0", wts); popf0 <- .xgb_sim_avg(models, "popf0", wts)
  ## PSUs within domains
  psu_key <- if (is.null(psu)) seq_len(n) else paste(dom_smp, as.character(psu), sep = "\r")
  if (anyNA(psu_key)) stop("psu: the sample has missing PSU ids.", call. = FALSE)
  psu_f <- match(psu_key, unique(psu_key))
  psu_dom <- dom_smp[match(seq_len(max(psu_f)), psu_f)]
  psu_by_dom <- unname(split(seq_len(max(psu_f)), factor(psu_dom, levels = unique(psu_dom))))
  ## EA term: one sample row per census cell
  ea <- NULL
  if (!is.null(s2)) {
    m <- match(as.character(cell_smp), as.character(cell_pop))
    if (anyDuplicated(m[!is.na(m)]))
      stop("ea_noise_var: the EA term needs one sample row per census cell (sub_domains must be EAs).", call. = FALSE)
    ea <- list(s2 = as.numeric(s2), smp_cell = m)
  }
  doms <- unique(c(sampled, unique(dom_pop)))
  ## base of the draws on the model scale: the fold booster for sampled domains' cells when conditioning, else the point fit
  base_pop <- as.numeric(hat_pop); if (condition) base_pop[pop_samp] <- popf0[pop_samp]
  list(condition = condition, cell_pop = as.character(cell_pop), cell_smp = as.character(cell_smp), s2_raw = s2,
       base_pop = base_pop, models = models, wts = wts, averaged = compiled, K = K, fold_row = fold_row, fold_pop = fold_pop,
       X_smp = X_smp, X_pop = X_pop, y_t = y_t, w_train = w_train,
       w_dom = as.numeric(w_dom), dom_smp = dom_smp, up = up, hat_pop = as.numeric(hat_pop), popf0 = popf0,
       oof0 = oof0,
       psu_f = psu_f, psu_by_dom = psu_by_dom, rows_by_dom = unname(split(seq_len(n), factor(dom_smp, levels = unique(dom_smp)))),
       dom_pop = dom_pop, pw_pop = as.numeric(pw_pop), transformation = transformation, ea = ea,
       domains_out = as.character(domains_out))
}

# Weighted average of one element over the configurations, those with weight zero left out.
.xgb_sim_avg <- function(models, el, wts) {
  use <- which(wts > 0)
  Reduce(`+`, lapply(use, function(j) wts[j] * models[[j]][[el]]))
}

# One replication (draws from the current RNG stream). cfg: NULL refreshes every configuration, a number only that one.
# Returns the area means in domains_out order and the drawn variance components.
.xgb_sim_rep <- function(S, cfg = NULL) {
  n <- length(S$y_t)
  ## 1. fixed part
  cnt_psu <- tabulate(unlist(lapply(S$psu_by_dom, function(p) p[sample.int(length(p), length(p), replace = TRUE)]),
                             use.names = FALSE), nbins = max(S$psu_f))
  w_r <- S$w_train * cnt_psu[S$psu_f]
  ## the refreshed predictions averaged over the configurations in use, less the same average of the refreshes on all rows
  wts <- if (is.null(cfg)) S$wts else as.numeric(seq_along(S$wts) == cfg)
  use <- which(wts > 0)
  avg <- function(f) Reduce(`+`, lapply(use, function(j) wts[j] * f(S$models[[j]])))
  oof <- S$oof0; Fc <- S$hat_pop
  ## xgb.train() takes a random number per call. With averaged settings the number of calls depends on the configurations
  ## and on the compiled refresh, so the state is put back after them. One configuration keeps the stream it always had.
  rng <- if (S$averaged) get(".Random.seed", envir = globalenv())
  for (k in seq_len(S$K)) {
    tr <- S$fold_row != k; ho <- which(S$fold_row == k); hp <- which(S$fold_pop == k)
    r <- lapply(use, function(j) {
      m <- S$models[[j]]
      .xgb_refresh_pred(m$fold_cache[[k]], m$fold_bst[[k]], S$X_smp[tr, , drop = FALSE], S$y_t[tr], w_r[tr], m$params, m$nrounds,
                        c(list(S$X_smp[ho, , drop = FALSE]), if (S$condition && length(hp)) list(S$X_pop[hp, , drop = FALSE])))
    })
    new <- function(i) Reduce(`+`, lapply(seq_along(use), function(q) wts[use[q]] * r[[q]][[i]]))
    oof[ho] <- S$oof0[ho] + new(1L) - avg(function(m) m$ref_oof[ho])
    if (S$condition && length(hp)) Fc[hp] <- S$popf0[hp] + new(2L) - avg(function(m) m$ref_pop[hp])
  }
  if (length(S$up)) {
    rf <- avg(function(m) .xgb_refresh_pred(m$cache, m$booster, S$X_smp, S$y_t, w_r, m$params, m$nrounds,
                                            list(S$X_pop[S$up, , drop = FALSE]))[[1L]])
    Fc[S$up] <- S$hat_pop[S$up] + rf - avg(function(m) m$ref_full)
  }
  if (S$averaged) assign(".Random.seed", rng, envir = globalenv())
  ## 2. variance components on a resample of whole sampled areas
  res <- S$y_t - oof
  ad <- S$rows_by_dom[sample.int(length(S$rows_by_dom), length(S$rows_by_dom), replace = TRUE)]
  idx <- unlist(ad, use.names = FALSE)
  dlab <- rep.int(seq_along(ad), lengths(ad))
  if (!is.null(S$ea)) {
    vf <- .megb_ea_sigma2(res[idx], dlab, S$ea$s2[idx])
    sa2 <- max(vf$sigma_a2, 0); se2 <- NA_real_
    v_row <- pmax(sa2 + S$ea$s2, 1e-12 * max(stats::var(res), 1e-12))
    wl <- rep(1, n)
  } else {
    vf <- .megb_ea_sigma2(res[idx], dlab, 0, S$w_dom[idx])
    se2 <- max(vf$sigma_a2, 1e-12); sa2 <- 0
    v_row <- rep(se2, n); wl <- S$w_dom
  }
  su2 <- max(vf$sigma_u2, 0); mu <- vf$mu
  ## 3. area effects (sampled given the out-of-fold residuals when conditioning, the rest from N(0, sigma_u^2))
  doms <- S$domains_out
  di <- match(S$dom_smp, doms)
  p <- wl / v_row
  ok <- !is.na(di) & S$condition
  A <- .megb_dom_sum(di[ok], p[ok], length(doms))
  Bv <- .megb_dom_sum(di[ok], (p * (res - mu))[ok], length(doms))
  u <- su2 * Bv / (1 + su2 * A) + sqrt(su2 / (1 + su2 * A)) * stats::rnorm(length(doms))
  z <- Fc + u[match(S$dom_pop, doms)]
  ## 4. EA errors
  if (!is.null(S$ea) && sa2 > 0) {
    a <- stats::rnorm(length(z), sd = sqrt(sa2))
    m <- if (S$condition) which(!is.na(S$ea$smp_cell)) else integer(0)
    if (length(m)) {
      lam <- sa2 / (sa2 + S$ea$s2[m])
      a[S$ea$smp_cell[m]] <- lam * (res[m] - mu - u[di[m]]) + sqrt(lam * S$ea$s2[m]) * stats::rnorm(length(m))
    }
    z <- z + a
  }
  if (S$transformation == "arcsin") z <- sin(pmin(pmax(z, 0), asin(1)))^2
  s <- rowsum(z * S$pw_pop, S$dom_pop, reorder = FALSE); wsum <- rowsum(S$pw_pop, S$dom_pop, reorder = FALSE)
  theta <- as.numeric((s / wsum)[doms, 1])
  list(theta = theta, sigma_u2 = su2, sigma_e2 = se2, sigma_a2 = sa2, mu = mu)
}

# All replications, one seed each, sequentially or on `cores` PSOCK workers. Each replication sets its own
# seed, so the draws are the same either way, for any number of workers.
# cfg_draws: NULL, or the configuration refreshed in each replication.
.xgb_sim_draws <- function(S, R, seed, cores = 1, cfg_draws = NULL) {
  seeds <- .megb_replicate_seeds(seed, R)
  cores <- if (is.null(cores) || !is.numeric(cores) || is.na(cores[1])) 1L else min(as.integer(cores[1]), R)
  if (cores > 1L) {
    ## the workers start with one OpenMP thread each (see the serial branch)
    old_omp <- Sys.getenv("OMP_NUM_THREADS", NA)
    Sys.setenv(OMP_NUM_THREADS = "1")
    cl <- tryCatch(.megb_make_cluster(cores), finally = if (is.na(old_omp)) Sys.unsetenv("OMP_NUM_THREADS") else
      Sys.setenv(OMP_NUM_THREADS = old_omp))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, .megb_par_init, serialize(S, NULL), .megb_pkg_id())
    message("xgb() simulation intervals: ", R, " replications on ", cores, " workers")
    out <- parallel::parLapplyLB(cl, seq_len(R), .xgb_sim_par_run, seeds = seeds, cfg_draws = cfg_draws, chunk.size = 2L)
  } else {
    ## xgboost copies each booster before its refresh with the process's default OpenMP thread count, all cores,
    ## although the refresh itself runs on one thread, and the waiting threads keep spinning. One thread for the
    ## replications made them about 1.4 times faster on 4 cores. Results do not depend on it.
    old_omp <- omp_default_threads_cpp(1L)
    on.exit(omp_default_threads_cpp(old_omp), add = TRUE)
    out <- vector("list", R)
    for (i in seq_len(R)) out[[i]] <- .megb_with_seed(seeds[i], .xgb_sim_rep(S, cfg_draws[i]))
  }
  list(theta = do.call(cbind, lapply(out, `[[`, "theta")),
       sigma_u2 = vapply(out, `[[`, 0, "sigma_u2"), sigma_e2 = vapply(out, `[[`, 0, "sigma_e2"),
       sigma_a2 = vapply(out, `[[`, 0, "sigma_a2"), mu = vapply(out, `[[`, 0, "mu"))
}
.xgb_sim_par_run <- function(i, seeds, cfg_draws = NULL)
  .megb_with_seed(seeds[i], .xgb_sim_rep(get("S", envir = .megb_par_env), cfg_draws[i]))

# Diagnostic detail, returned in sim_diag$detail with sim_detail = TRUE. On the model scale. cells holds each census
# cell's domain, id, population weight and the base of the draws (the out-of-domain fold booster for sampled domains
# when conditioning, the point fit otherwise). rows holds each sample row's domain, cell id, transformed outcome,
# out-of-fold prediction and noise variance (NA without ea_noise_var).
.xgb_sim_detail <- function(S) {
  list(cells = data.frame(domain = S$dom_pop, cell = S$cell_pop, pop_weight = S$pw_pop, base = S$base_pop,
                          stringsAsFactors = FALSE),
       rows = data.frame(domain = S$dom_smp, cell = S$cell_smp, y_t = S$y_t, oof = S$oof0,
                         s2 = if (is.null(S$s2_raw)) NA_real_ else S$s2_raw, stringsAsFactors = FALSE))
}
