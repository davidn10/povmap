## Helpers for xgb_tune(search = "random").
##
## Random search samples from CONTINUOUS RANGES rather than from a coarse
## candidate pool, because sampling a pool just reproduces the limitation of the
## grid it replaces. Parameters spanning orders of magnitude are drawn
## log-uniformly, since the difference between eta 0.01 and 0.05 matters far more
## than between 0.25 and 0.29 and a uniform draw spends most of its budget at the
## insensitive end.

## Default search ranges (the shared XGBoost estimation convention, v0.6). Only these six vary unless the caller names more in
## `bounds`; a user exploring depth should not silently get gamma and alpha
## moving as well.
.XGB_DEFAULT_BOUNDS <- list(
  eta              = c(0.01, 0.3),
  max_depth        = c(1, 12),
  min_child_weight = c(1, 1000),
  subsample        = c(0.5, 1.0),
  colsample_bytree = c(0.1, 1.0),
  lambda           = c(0.01, 10000),
  ## nround is searched rather than fixed by early stopping: unit-level
  ## stopping underfits a domain-level objective (measured: patience 20
  ## halted at 34 rounds when the optimum was near 1258, halving the r2).
  nround           = c(50, 3000)
)

## Default sampling scale per parameter.
##   "log"     - spans orders of magnitude
##   "int"     - integer valued
##   "zeroinf" - non-negative with a point mass at zero; log is impossible at 0
##               and a plain uniform spends the budget on values nobody wants
##   "linear"  - everything else
.XGB_DEFAULT_SCALE <- list(
  eta               = "log",
  min_child_weight  = "log",
  lambda            = "log",
  max_depth         = "int",
  alpha             = "zeroinf",
  gamma             = "linear",
  subsample         = "linear",
  colsample_bytree  = "linear",
  colsample_bylevel = "linear",
  colsample_bynode  = "linear",
  max_delta_step    = "linear",
  nround            = "int"
)

#' Normalise one bounds entry
#'
#' Accepts either the short form \code{c(lo, hi)}, which inherits the
#' parameter's default scale, or the explicit form
#' \code{list(range = c(lo, hi), scale = "log")}. The short form deliberately
#' avoids \code{c(0.01, 0.3, "log")}, which would coerce the numbers to
#' character.
#' @keywords internal
.xgb_norm_bound <- function(param, b) {
  default_scale <- .XGB_DEFAULT_SCALE[[param]]
  if (is.null(default_scale)) default_scale <- "linear"
  if (is.list(b)) {
    rng <- b$range
    scl <- if (is.null(b$scale)) default_scale else b$scale
    p0  <- if (is.null(b$p0)) 0.5 else b$p0
  } else {
    rng <- b
    scl <- default_scale
    p0  <- 0.5
  }
  if (length(rng) != 2L || !is.numeric(rng) || any(!is.finite(rng)))
    stop("bounds for '", param, "' must be a numeric c(lo, hi).", call. = FALSE)
  if (rng[2] < rng[1])
    stop("bounds for '", param, "': upper limit is below the lower limit.", call. = FALSE)
  if (scl == "log" && rng[1] <= 0)
    stop("bounds for '", param, "' use a log scale, so the lower limit must be > 0.",
         call. = FALSE)
  list(range = rng, scale = scl, p0 = p0)
}

#' Draw n configurations from the bounds
#' @keywords internal
.xgb_sample_bounds <- function(bounds, n) {
  cols <- lapply(names(bounds), function(p) {
    s  <- .xgb_norm_bound(p, bounds[[p]])
    lo <- s$range[1]; hi <- s$range[2]
    if (s$scale == "log") {
      exp(stats::runif(n, log(lo), log(hi)))
    } else if (s$scale == "int") {
      if (hi == lo) rep(as.integer(lo), n)
      else sample(seq.int(as.integer(lo), as.integer(hi)), n, replace = TRUE)
    } else if (s$scale == "zeroinf") {
      ifelse(stats::runif(n) < s$p0, 0, stats::runif(n, lo, hi))
    } else {
      stats::runif(n, lo, hi)
    }
  })
  names(cols) <- names(bounds)
  as.data.frame(cols, stringsAsFactors = FALSE)
}

#' Where does the selected value sit inside its range?
#'
#' Returns the position as a fraction of the range together with a boundary
#' flag. An optimum sitting on an edge means the range was too narrow, and the
#' caller should widen it rather than have the search silently truncate.
#' @keywords internal
.xgb_bounds_position <- function(bounds, chosen, tol = 0.05) {
  rows <- lapply(names(bounds), function(p) {
    s <- .xgb_norm_bound(p, bounds[[p]])
    lo <- s$range[1]; hi <- s$range[2]; v <- chosen[[p]]
    pos <- if (hi > lo) {
      if (s$scale == "log") (log(v) - log(lo)) / (log(hi) - log(lo))
      else (v - lo) / (hi - lo)
    } else 0.5
    data.frame(parameter = p, lower = lo, upper = hi, scale = s$scale,
               selected = v, position = pos,
               at_boundary = isTRUE(pos <= tol || pos >= 1 - tol),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

## ---------------------------------------------------------------------------
## Shared scoring
##
## Grid, random and Bayesian search all score a configuration the same way:
## grouped CV holding out whole clusters, predictions aggregated to weighted
## domain means, mean squared error at the DOMAIN level. Keeping that in one
## place is the point -- reimplementing it per optimiser is how the metric
## drifts between search modes.
## ---------------------------------------------------------------------------

## Checks the early cuts of xgb_tune() and puts them in the order of the folds.
.xgb_check_cuts <- function(cuts, keep_oof, overfit_ratio) {
  if (is.null(cuts)) return(NULL)
  k <- suppressWarnings(as.integer(names(cuts)))
  if (!is.numeric(cuts) || !length(cuts) || length(k) != length(cuts) || anyNA(k) || any(k < 1) || anyDuplicated(k) ||
      any(as.character(k) != names(cuts)) || anyNA(cuts) || any(cuts <= 0 | cuts > 1))
    stop("cuts must be shares between 0 and 1, named by a number of folds, for example c(\"1\" = 0.66, \"2\" = 0.4).", call. = FALSE)
  if (isTRUE(keep_oof) || isTRUE(overfit_ratio))
    stop("cuts leaves some configurations without a score on every fold, so it can't be used with keep_oof or overfit_ratio.",
         call. = FALSE)
  cuts[order(k)]
}

#' Score every row of a tuning grid by grouped cross-validation
#'
#' Assumes a foreach parallel backend is already registered by the caller.
#' Work is flattened over (fold, configuration) pairs so a single-row grid, as
#' produced by each Bayesian optimisation step, still uses the whole backend.
#'
#' @return list with `OPT` and `ITER`, both configurations x folds, and
#'   `domain_labels`, the held-out domain means per fold
#' @keywords internal
#' Training weights exactly as xgb() passes them to xgboost
#'
#' xgb() rescales the survey weights within each domain to sum to the domain's
#' row count (rescale_weights = TRUE), divides by their mean (whether or not it
#' rescaled), and point_estim_xgb() divides by the mean once more (with the
#' heteroscedasticity factor `het`, variance_y^-0.5 row by row, or 1 when
#' variance_y is NULL). The second division is reproduced rather than skipped
#' so the weights match bit for bit. xgb_tune scored its fold models on the raw
#' survey weights until 2026-10, so min_child_weight and lambda acted on a scale
#' hundreds of times larger than the fit's.
#' @noRd
.xgb_fit_weights <- function(w, dom, rescale_weights = TRUE, het = 1) {
  w <- as.numeric(w)
  if (rescale_weights) {
    domain_sum_wts <- ave(w, dom, FUN = sum)
    domain_n <- ave(w, dom, FUN = length)
    w <- w * domain_n / domain_sum_wts
  }
  w <- w / mean(w)
  w * het / mean(w * het)
}

.xgb_score_configs <- function(tunegrid, X_final, X_smp, Y_smp, smp_weights,
                               cluster_col, cluster, domains, folds,
                               early_stopping_rounds = NULL, nrounds_max = 3000,
                               seed = NULL, dots = list(), rescale_weights = TRUE,
                               het = NULL, fit_seed = seed, y_resp = NULL, back = NULL, keep_oof = FALSE, train_loss = FALSE,
                               cuts = NULL, area_errors = FALSE, by_size = FALSE, protect = NULL) {
  ## area_errors: also return the squared error of every area. by_size: areas count by their number of sample rows.
  ## protect: rows of tunegrid that the early cuts never drop.
  ## scoring labels: the transformed outcome, or the raw one when scored on the response scale
  Y_score <- if (is.null(y_resp)) Y_smp[, 1] else y_resp
  dom_all <- X_smp[[paste0(domains)]]
  ## heteroscedasticity factor for rows `r` (variance_y^-0.5), or 1 without variance_y
  het_rows <- function(r) if (is.null(het)) 1 else het[r]
  nrow_g <- nrow(tunegrid)
  es_on  <- !is.null(early_stopping_rounds)
  OPT    <- matrix(NA_real_, nrow = nrow_g, ncol = folds)
  ITER   <- matrix(NA_real_, nrow = nrow_g, ncol = folds)
  domain_labels_list <- vector("list", folds)

  ## per-fold quantities that do not depend on the configuration
  fold_info <- vector("list", folds)
  for (fold in seq_len(folds)) {
    hold <- cluster_col$fold == fold
    fold_df <- data.frame(labels = Y_score[hold],
                          domains = X_smp[hold, ][[paste0(domains)]],
                          wts = smp_weights[hold])
    domain_labels_list[[fold]] <- sapply(split(fold_df, fold_df$domains),
                                         function(g) stats::weighted.mean(g$labels, w = g$wts))
    train_rows <- !hold
    if (es_on) {
      ## Inner early-stopping group, carved from the TRAINING clusters so the
      ## held-out fold stays purely for scoring.
      tr_clusters  <- unique(cluster_col[[cluster]][train_rows])
      val_clusters <- sample(tr_clusters, max(1L, round(0.1 * length(tr_clusters))))
      es_val   <- train_rows & (cluster_col[[cluster]] %in% val_clusters)
      es_train <- train_rows & !es_val
    } else {
      es_val <- NULL; es_train <- train_rows
    }
    ## Each fold model is weighted as xgb() would weight a fit on its training
    ## rows. Scoring below keeps the survey weights: they define the held-out
    ## direct means, and a within-domain constant would not change them anyway.
    w_train <- .xgb_fit_weights(as.matrix(smp_weights)[es_train, ], dom_all[es_train], rescale_weights,
                                het_rows(es_train))
    w_val   <- if (es_on) .xgb_fit_weights(as.matrix(smp_weights)[es_val, ], dom_all[es_val], rescale_weights,
                                           het_rows(es_val)) else NULL
    ## training-loss scoring: the held-out rows weighted as the model would weight them
    w_hold <- if (train_loss) .xgb_fit_weights(as.matrix(smp_weights)[hold, ], dom_all[hold], rescale_weights, het_rows(hold)) else NULL
    fold_info[[fold]] <- list(hold = hold, es_train = es_train, es_val = es_val,
                              w_train = w_train, w_val = w_val, w_hold = w_hold)
  }

  ## Without cuts there is one stage with every configuration and fold. With early cuts the folds are scored in stages, and
  ## after each stage the configurations with the lowest mean score so far go on.
  cut_at <- as.integer(names(cuts)); stages <- unique(c(cut_at[cut_at < folds], folds))
  res <- NULL; alive <- seq_len(nrow_g); as_list <- keep_oof || area_errors
  ## sample rows by fold: with by_size the mean over folds is then the mean over all sample rows
  fold_n <- if (by_size) as.numeric(table(factor(cluster_col$fold, levels = seq_len(folds)))) else NULL
  err <- vector("list", folds)
  for (s in seq_along(stages)) {
  to <- stages[s]
  tasks <- expand.grid(row = alive, fold = (if (s == 1L) 1L else stages[s - 1L] + 1L):to)
  part <- foreach::foreach(t = seq_len(nrow(tasks)), .combine = if (as_list) c else rbind,
                          .packages = "xgboost") %dopar% {
    row <- tasks$row[t]; fold <- tasks$fold[t]
    fi <- fold_info[[fold]]
    params <- c(list(
      max_depth         = tunegrid$max_depth[row],
      colsample_bytree  = tunegrid$colsample_bytree[row],
      colsample_bylevel = tunegrid$colsample_bylevel[row],
      colsample_bynode  = tunegrid$colsample_bynode[row],
      subsample         = tunegrid$subsample[row],
      min_child_weight  = tunegrid$min_child_weight[row],
      eta               = tunegrid$eta[row],
      gamma             = tunegrid$gamma[row],
      max_delta_step    = tunegrid$max_delta_step[row],
      lambda            = tunegrid$lambda[row],
      alpha             = tunegrid$alpha[row]), dots)
    if (!is.null(fit_seed)) params$seed <- fit_seed

    dtrain <- xgboost::xgb.DMatrix(data = data.matrix(X_final[fi$es_train, ]),
                                   label = Y_smp[fi$es_train, ],
                                   weight = fi$w_train)
    if (es_on) {
      dvalid <- xgboost::xgb.DMatrix(data = data.matrix(X_final[fi$es_val, ]),
                                     label = Y_smp[fi$es_val, ],
                                     weight = fi$w_val)
      fit <- xgboost::xgb.train(data = dtrain, params = params, nrounds = nrounds_max,
                                evals = list(valid = dvalid),
                                early_stopping_rounds = early_stopping_rounds, verbose = 0)
      bi <- suppressWarnings(as.integer(xgboost::xgb.attr(fit, "best_iteration")))
      best_iter <- if (length(bi) == 1L && !is.na(bi)) bi + 1L else nrounds_max
    } else {
      fit <- xgboost::xgb.train(data = dtrain, params = params,
                                nrounds = tunegrid$nround[row], verbose = 0)
      best_iter <- tunegrid$nround[row]
    }

    hat <- predict(fit, data.matrix(X_final[fi$hold, ]))
    hat_raw <- hat
    if (!is.null(back)) hat <- back(hat)
    dh  <- data.frame(hat = hat,
                      domains = X_smp[fi$hold, ][[paste0(domains)]],
                      labels = Y_score[fi$hold],
                      wts = smp_weights[fi$hold])
    g   <- split(dh, dh$domains)
    mh  <- sapply(g, function(z) stats::weighted.mean(z$hat, w = z$wts))
    ml  <- sapply(g, function(z) stats::weighted.mean(z$labels, w = z$wts))
    loss <- if (train_loss) sum(fi$w_hold * (Y_smp[fi$hold, ] - hat_raw)^2) / sum(fi$w_hold) else
      if (by_size) stats::weighted.mean((ml - mh)^2, vapply(g, nrow, 1)) else mean((ml - mh)^2)
    v <- c(row = row, fold = fold, mse = loss, best_iter = best_iter)
    if (as_list) list(list(v = v, hat = if (keep_oof) hat_raw, err = if (area_errors) (ml - mh)^2, n = if (area_errors) vapply(g, nrow, 1))) else v
  }
  if (area_errors) {
    for (r in part) {
      f <- r$v[["fold"]]
      if (is.null(err[[f]])) err[[f]] <- list(domain = names(r$err), n = unname(r$n), e = matrix(NA_real_, length(r$err), nrow_g))
      err[[f]]$e[, r$v[["row"]]] <- r$err
    }
    if (!keep_oof) part <- do.call(rbind, lapply(part, `[[`, "v"))
  }
  if (length(stages) == 1L) {
    res <- part
  } else {
    part <- matrix(as.numeric(part), ncol = 4)
    res <- rbind(res, part)
  }
  if (to < folds) {
    OPT[part[, 1:2, drop = FALSE]] <- part[, 3]
    n_keep <- min(length(alive), max(1L, round(cuts[[as.character(to)]] * nrow_g)))
    if (!is.null(protect)) n_keep <- min(length(alive), max(1L, round(cuts[[as.character(to)]] * (nrow_g - length(protect)))))
    alive <- alive[order(.xgb_fold_mean(OPT[alive, seq_len(to), drop = FALSE], fold_n[seq_len(to)]))[seq_len(n_keep)]]
    alive <- union(alive, protect)
  }
  }
  oof_pred <- NULL
  if (keep_oof) {
    ## out-of-fold predictions on the model (transformed) scale, one column per configuration
    oof_pred <- matrix(NA_real_, nrow = nrow(X_final), ncol = nrow_g)
    for (r in res) oof_pred[cluster_col$fold == r$v[["fold"]], r$v[["row"]]] <- r$hat
    res <- do.call(rbind, lapply(res, `[[`, "v"))
  }
  res <- matrix(as.numeric(res), ncol = 4)
  for (k in seq_len(nrow(res))) {
    OPT[res[k, 1], res[k, 2]]  <- res[k, 3]
    ITER[res[k, 1], res[k, 2]] <- res[k, 4]
  }
  out <- list(OPT = OPT, ITER = ITER, domain_labels = domain_labels_list, oof_pred = oof_pred)
  if (by_size) out$fold_n <- fold_n
  if (area_errors)
    out$area_errors <- list(areas = do.call(rbind, lapply(seq_len(folds), function(f) data.frame(domain = err[[f]]$domain, fold = f, n = err[[f]]$n))),
                            sq_error = do.call(rbind, lapply(err, `[[`, "e")))
  out
}

## Mean of each configuration's fold scores, or the mean weighted by the folds' sample rows.
.xgb_fold_mean <- function(cv, fold_n = NULL)
  if (is.null(fold_n)) rowMeans(cv) else as.numeric(cv %*% (fold_n / sum(fold_n)))

## The reference configuration of xgb_tune(): "default" or a list or one-row data.frame that names all twelve values.
.xgb_check_reference <- function(reference) {
  if (is.null(reference)) return(NULL)
  if (identical(reference, "default")) reference <- .XGB_DEFAULT_SET
  reference <- as.list(reference)
  names(reference)[names(reference) == "nrounds"] <- "nround"
  miss <- setdiff(.xgb_hp_names, names(reference)); extra <- setdiff(names(reference), .xgb_hp_names)
  if (length(miss) || length(extra) || any(lengths(reference) != 1L) || !all(vapply(reference, function(v) is.numeric(v) && is.finite(v), TRUE)))
    stop("reference must be \"default\" or name one value for each of the twelve hyperparameters",
         if (length(miss)) paste0(" (missing: ", paste(miss, collapse = ", "), ")"),
         if (length(extra)) paste0(" (not recognised: ", paste(extra, collapse = ", "), ")"), ".", call. = FALSE)
  as.data.frame(lapply(reference[.xgb_hp_names], as.numeric))
}
