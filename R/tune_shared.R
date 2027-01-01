# Internal: the tuning search shared by megb() and xgb() (tune_rule = "shared", opt-in, 1 Jan 2027).
#
# One search for both functions, on the trees alone, without megb()'s random effect.
#
#  1. Candidates. n_iter random settings from the ranges of xgb_tune(search = "random"), the default settings of xgb()
#     and one simple setting (shallow trees). The last two are always scored on every fold.
#  2. Scoring. One split of the sampled areas into 10 even folds. A setting's error is the squared error of the
#     held-out area means on the model scale, with areas weighted by their number of sample rows. The weakest random
#     settings are dropped after folds 1, 2 and 5. The scoring fits use 64 bins, twice the learning rate and half the
#     rounds.
#  3. Choice. Every setting whose error is within one paired standard error (over areas) of the lowest, best first, up
#     to `max_settings`. The final fits average these settings with equal weight.
#
# What differs between the functions is in .tune_shared_spec() and nowhere else.

## The values of the search, one place for both functions. tune_args changes them by name.
##   max_depth       the depths of the random settings (spread evenly over them)
##   subsample, colsample_bytree   the shares of rows and covariates, for every setting
##   max_settings    at most this many settings are averaged
##   runs            fits per setting (bags)
##   faster_final    TRUE: the final fits also use twice the learning rate and half the rounds
.tune_shared_spec <- function(what, tune_args = list()) {
  spec <- switch(what,
    megb = list(engine = "lightgbm", n_iter = 50L, max_depth = c(1, 2, 3, 4, 6), subsample = 1, colsample_bytree = 1,
                simple = TRUE, max_settings = 3L, runs = 1L, faster_final = TRUE),
    xgb  = list(engine = "xgboost", n_iter = 50L, max_depth = 6, subsample = 0.75, colsample_bytree = 0.75,
                simple = TRUE, max_settings = 8L, runs = 5L, faster_final = TRUE))
  if (!is.list(tune_args) || (length(tune_args) && (is.null(names(tune_args)) || any(!nzchar(names(tune_args))) || anyDuplicated(names(tune_args)))))
    stop("tune_args must be a list in which every element has its own name.", call. = FALSE)
  bad <- setdiff(names(tune_args), setdiff(names(spec), "engine"))
  if (length(bad))
    stop("tune_args has unknown names for tune_rule = \"shared\": ", paste(bad, collapse = ", "), ". Known are ",
         paste(setdiff(names(spec), "engine"), collapse = ", "), ".", call. = FALSE)
  spec[names(tune_args)] <- tune_args
  whole <- function(nm, lo) {
    v <- spec[[nm]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < lo || v != round(v))
      stop("tune_args$", nm, " must be a whole number of at least ", lo, ".", call. = FALSE)
    as.integer(v)
  }
  spec$n_iter <- whole("n_iter", 2); spec$max_settings <- whole("max_settings", 1); spec$runs <- whole("runs", 1)
  if (!is.numeric(spec$max_depth) || !length(spec$max_depth) || anyNA(spec$max_depth) || any(spec$max_depth < 1 | spec$max_depth != round(spec$max_depth)))
    stop("tune_args$max_depth must hold whole numbers of at least 1.", call. = FALSE)
  for (nm in c("subsample", "colsample_bytree"))
    if (!is.numeric(spec[[nm]]) || length(spec[[nm]]) != 1L || is.na(spec[[nm]]) || spec[[nm]] <= 0 || spec[[nm]] > 1)
      stop("tune_args$", nm, " must be one number above 0 and at most 1.", call. = FALSE)
  for (nm in c("simple", "faster_final"))
    if (!is.logical(spec[[nm]]) || length(spec[[nm]]) != 1L || is.na(spec[[nm]])) stop("tune_args$", nm, " must be TRUE or FALSE.", call. = FALSE)
  spec
}

.TUNE_SHARED_KEEP <- c(0.66, 0.4, 0.2)                # share of the random settings kept after folds 1, 2 and 5
.TUNE_SHARED_STEPS <- list(1L, 2L, 3:5, 6:10)
.TUNE_SHARED_SIMPLE <- list(nround = 600, max_depth = 2, min_child_weight = 10, eta = 0.025, lambda = 1)

## The candidates: random settings (rows 1 to n_iter), xgb()'s default settings, and the simple setting. Draws from R's stream.
.tune_shared_candidates <- function(spec) {
  n <- spec$n_iter
  first <- as.data.frame(lapply(lapply(formals(xgb_tune)[.xgb_hp_names], eval), function(v) as.numeric(v[1])))
  rand <- first[rep(1L, n), ]
  b <- .xgb_sample_bounds(.XGB_DEFAULT_BOUNDS, n)
  rand[names(b)] <- b
  rand$max_depth <- rep_len(spec$max_depth, n)
  ref <- .XGB_DEFAULT_SET; names(ref)[names(ref) == "nrounds"] <- "nround"
  ref <- as.data.frame(ref)[.xgb_hp_names]
  cand <- rbind(rand, ref)
  type <- c(rep("random", n), "default")
  if (spec$simple) {
    s <- ref; s[names(.TUNE_SHARED_SIMPLE)] <- .TUNE_SHARED_SIMPLE
    cand <- rbind(cand, s); type <- c(type, "simple")
  }
  cand$subsample <- spec$subsample
  cand$colsample_bytree <- spec$colsample_bytree
  rownames(cand) <- NULL
  list(cand = cand, type = type)
}
.tune_shared_faster <- function(cand) {
  cand$eta <- pmin(1, 2 * cand$eta); cand$nround <- pmax(1, round(cand$nround / 2))
  cand
}

## The held-out predictions of setting i on fold k. S holds the data and the settings. The fold's data set is built once
## per process and kept in S$cache, an environment.
.tune_shared_fit <- function(i, k, S) {
  h <- S$fold == k
  key <- paste0("d", k)
  if (is.null(S$cache[[key]])) {
    w <- .xgb_fit_weights(S$w[!h], S$dom[!h], S$rescale_weights, S$het[!h])
    S$cache[[key]] <- if (S$engine == "lightgbm")
      .xgb_lgb_dataset(S$X[!h, , drop = FALSE], S$y[!h], w, list(max_bin = 64L))
    else xgboost::xgb.DMatrix(S$X[!h, , drop = FALSE], label = S$y[!h], weight = w, nthread = 1)
  }
  p <- c(as.list(S$score[i, setdiff(.xgb_hp_names, "nround")]), list(nthread = 1, max_bin = 64L))
  if (S$engine == "lightgbm") {
    p$colsample_bylevel <- NULL
    b <- lightgbm::lgb.train(.xgb_lgb_params(p, S$seed, TRUE), S$cache[[key]], nrounds = S$score$nround[i], verbose = -1L)
    r <- stats::predict(b, S$X[h, , drop = FALSE])
    .xgb_lgb_free(b)
  } else {
    b <- xgboost::xgb.train(c(p, list(seed = S$seed)), S$cache[[key]], nrounds = S$score$nround[i], verbose = 0)
    r <- stats::predict(b, S$X[h, , drop = FALSE])
  }
  as.numeric(r)
}
.tune_shared_par_init <- function(S, expect) {
  .megb_par_init(S, expect)
  .megb_par_env$S$cache <- new.env(parent = emptyenv())
  invisible(NULL)
}
.tune_shared_par_run <- function(ik) .tune_shared_fit(ik[1], ik[2], get("S", envir = .megb_par_env))

## The settings within one paired standard error of the lowest error, best first. E: areas in rows, settings in columns.
.tune_shared_near <- function(E, cap) {
  m <- colMeans(E); b <- which.min(m)
  d <- E - E[, b]
  near <- colMeans(d) <= apply(d, 2, stats::sd) / sqrt(nrow(d))
  near[b] <- TRUE
  o <- order(m)
  utils::head(o[near[o]], cap)
}

## The search. y: outcome on the model scale. X: numeric matrix of covariates. dom: areas. w: survey weights or NULL.
## het: variance factor of each row (variance_y^-0.5) or NULL. Returns the chosen settings in `configs` (columns as in
## xgb(configs = )), all candidates with their scores in `table`, and the errors by area in `area_errors`.
## R's random number stream is left as it was.
.tune_shared <- function(y, X, dom, w = NULL, het = NULL, spec, seed = NULL, cores = 1L, rescale_weights = TRUE) {
  t0 <- proc.time()[["elapsed"]]
  dom <- as.character(dom); y <- as.numeric(y); n <- length(y)
  X <- unname(as.matrix(X)); storage.mode(X) <- "double"
  w <- if (is.null(w)) rep(1, n) else as.numeric(w)
  het <- if (is.null(het)) rep(1, n) else as.numeric(het)
  if (anyNA(y) || anyNA(w) || anyNA(dom)) stop("The tuning search needs an outcome, a weight and an area in every sample row.", call. = FALSE)
  if (spec$engine == "lightgbm" && !requireNamespace("lightgbm", quietly = TRUE))
    stop("tune_rule = \"shared\" needs the lightgbm package for megb().", call. = FALSE)
  u <- unique(dom); W <- as.numeric(rowsum(w, dom)[u, 1]); nn <- as.numeric(table(dom)[u])
  if (length(u) < 10L) stop("tune_rule = \"shared\" needs at least 10 sampled areas, one for each fold.", call. = FALSE)
  if (any(!is.finite(W)) || any(W <= 0)) stop("tune_rule = \"shared\" needs a positive sum of survey weights in every sampled area.", call. = FALSE)
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max - 104729L, 1L)
  area_mean <- function(v) as.numeric(rowsum(v * w, dom)[u, 1]) / W
  truth <- area_mean(y)
  .megb_keep_rng({
    set.seed(seed)
    fold_area <- sample(rep_len(seq_len(10L), length(u)))
    cs <- .tune_shared_candidates(spec)
  })
  N <- nrow(cs$cand); nr <- spec$n_iter; fixed <- seq_len(N)[-seq_len(nr)]
  S <- list(y = y, X = X, w = w, het = het, dom = dom, fold = fold_area[match(dom, u)], score = .tune_shared_faster(cs$cand),
            engine = spec$engine, seed = as.integer(seed), rescale_weights = isTRUE(rescale_weights), cache = new.env(parent = emptyenv()))
  cores <- if (is.null(cores) || !is.numeric(cores) || is.na(cores[1])) 1L else max(1L, as.integer(cores[1]))
  cl <- NULL
  if (cores > 1L) {
    old_omp <- Sys.getenv("OMP_NUM_THREADS", NA); Sys.setenv(OMP_NUM_THREADS = "1")
    cl <- tryCatch(.megb_make_cluster(cores), finally = if (is.na(old_omp)) Sys.unsetenv("OMP_NUM_THREADS") else Sys.setenv(OMP_NUM_THREADS = old_omp))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, .tune_shared_par_init, serialize(S[names(S) != "cache"], NULL), .megb_pkg_id())
  }
  E <- matrix(NA_real_, length(u), N)
  alive <- seq_len(nr)
  for (j in seq_along(.TUNE_SHARED_STEPS)) {
    tasks <- unlist(lapply(.TUNE_SHARED_STEPS[[j]], function(k) lapply(c(alive, fixed), function(i) c(i, k))), recursive = FALSE)
    res <- if (is.null(cl)) .megb_keep_rng(lapply(tasks, function(ik) .tune_shared_fit(ik[1], ik[2], S))) else
      parallel::parLapplyLB(cl, tasks, .tune_shared_par_run, chunk.size = 1L)
    for (t in seq_along(tasks)) {
      i <- tasks[[t]][1]; k <- tasks[[t]][2]
      v <- numeric(n); v[S$fold == k] <- res[[t]]
      q <- fold_area == k
      E[q, i] <- (truth[q] - area_mean(v)[q])^2
    }
    if (j < length(.TUNE_SHARED_STEPS)) {
      ## as tested: the default settings take one of the places, but are scored on every fold either way
      q <- fold_area <= max(.TUNE_SHARED_STEPS[[j]]); cc <- c(alive, nr + 1L)
      m <- colSums(E[q, cc, drop = FALSE] * nn[q])
      alive <- setdiff(cc[order(m)][seq_len(min(length(alive), max(1L, round(.TUNE_SHARED_KEEP[j] * nr))))], nr + 1L)
    }
  }
  fin <- sort(c(alive, fixed))
  Ew <- E[, fin, drop = FALSE] * nn / mean(nn)
  if (any(!is.finite(Ew))) stop("the tuning search gave errors that are not finite.", call. = FALSE)
  pick <- fin[.tune_shared_near(Ew, spec$max_settings)]
  final <- if (spec$faster_final) S$score else cs$cand
  score <- rep(NA_real_, N); score[fin] <- colMeans(Ew)
  configs <- final[pick, ]
  names(configs)[names(configs) == "nround"] <- "nrounds"
  configs$weight <- 1 / length(pick); configs$cv_score <- score[pick]; configs$rank <- seq_along(pick)
  rownames(configs) <- NULL
  table <- cbind(cs$cand, type = cs$type, cv_score = score, chosen = seq_len(N) %in% pick)
  ae <- E[, fin, drop = FALSE]; colnames(ae) <- fin
  list(rule = "shared", configs = configs, types = cs$type[pick], table = table, spec = spec, seed = seed,
       areas = data.frame(area = u, n = nn, fold = fold_area, stringsAsFactors = FALSE), area_errors = ae,
       seconds = proc.time()[["elapsed"]] - t0)
}

## megb(tune_rule = "shared"): the checks that need no data, and the specification. explicit: names of megb() arguments the
## call sets that the search decides itself.
.megb_shared_check <- function(tune_args, explicit, gradient_params, gbm_engine, cv_folds, uncertainty) {
  bad <- function(...) stop("tune_rule = \"shared\" ", ..., call. = FALSE)
  spec <- .tune_shared_spec("megb", tune_args)
  if (gbm_engine != "lightgbm") bad("needs gbm_engine = \"lightgbm\", megb()'s default.")
  if (cv_folds != "domain") bad("needs cv_folds = \"domain\".")
  if (uncertainty == "simulation") bad("needs uncertainty = \"bootstrap\", because the simulation draws build on one run of the EM.")
  if (length(explicit)) bad("sets ", paste(explicit, collapse = ", "), " itself, so leave it out of the call. ",
                            "tune_args holds the values that can be changed.")
  own <- intersect(names(gradient_params), c(.xgb_hp_names, "nrounds", "learning_rate", "reg_lambda", "reg_alpha", "min_split_loss"))
  if (length(own)) bad("chooses the boosting parameters, so leave them out of gradient_params (given: ", paste(own, collapse = ", "), ").")
  .require_fastmegb()
  if (!isTRUE(get0(".keeps_all_rounds", envir = asNamespace("fastmegb"), inherits = FALSE)))
    bad("needs a fastmegb version from 1 Jan 2027 or later. Earlier versions drop boosting rounds also with early_stopping = FALSE.")
  spec
}

## The settings of each run of the EM: every chosen setting `runs` times, the best first.
.megb_shared_bags <- function(tuned, gradient_params) {
  cf <- tuned$configs; hp <- setdiff(sub("^nround$", "nrounds", .xgb_hp_names), "colsample_bylevel")
  idx <- rep(seq_len(nrow(cf)), tuned$spec$runs)
  bags <- lapply(idx, function(k) utils::modifyList(as.list(gradient_params), as.list(cf[k, hp])))
  rec <- data.frame(bag = seq_along(idx), rank = idx, type = tuned$types[idx], cf[idx, hp], cv_score = cf$cv_score[idx], row.names = NULL)
  attr(bags, "settings") <- cf[idx, c("max_depth", "min_child_weight", "eta", "nrounds", "lambda")]
  list(bags = bags, record = rec)
}

## xgb(tune_rule = "shared"): the checks that need no data, and the specification.
.xgb_shared_check <- function(tune, tune_args, n_bag_given, hp_given, configs, pool_tune, gb, transformation) {
  if (!isTRUE(tune)) stop("tune_rule = \"shared\" needs tune = TRUE.", call. = FALSE)
  if (n_bag_given) stop("tune_rule = \"shared\" sets n_bag itself, so leave it out of the call. Use tune_args = list(runs = ) instead.", call. = FALSE)
  spec <- .tune_shared_spec("xgb", tune_args)
  .xgb_check_tune(TRUE, list(), hp_given, configs, pool_tune, gb, transformation)
  spec
}
