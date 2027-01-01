# xgb(bootstrap_method = "simulation"): draws of the area means given the sample (R/xgb_sim.R).

src <- readLines(test_path("test_xgb_oof_pools.R"))
eval(parse(text = src[seq_len(grep("^cfg_b <-", src))]))

sim_fit <- function(d, ...) {
  a <- utils::modifyList(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop,
                              pop_weights = "npop", domains = "dom", sub_domains = "sub", transformation = "arcsin",
                              bootstrap = TRUE, B = 30, L = 10, seed = 11, nrounds = 15, max_depth = 2, eta = 0.3,
                              min_child_weight = 1, subsample = 0.6, colsample_bytree = 0.6), list(...))
  suppressWarnings(suppressMessages(utils::capture.output(res <- do.call(povmap::xgb, a))))
  res
}

test_that("the leaf refresh keeps the booster and is deterministic", {
  skip_if_not_installed("xgboost")
  set.seed(1); X <- matrix(rnorm(600), 200); y <- X[, 1] + rnorm(200)
  p <- list(max_depth = 2, eta = 0.3, subsample = 0.6, nthread = 1)
  b <- xgboost::xgb.train(params = p, data = xgboost::xgb.DMatrix(X, label = y), nrounds = 10, verbose = 0)
  p0 <- predict(b, X); w <- tabulate(sample.int(200, 200, TRUE), 200)
  r1 <- povmap:::.xgb_refresh(b, X, y, w, p, 10); r2 <- povmap:::.xgb_refresh(b, X, y, w, p, 10)
  expect_identical(predict(b, X), p0)
  expect_identical(predict(r1, X), predict(r2, X))
  expect_false(isTRUE(all.equal(predict(r1, X), p0)))
})

test_that("xgb(bootstrap_method = \"simulation\") keeps the point estimate and reports draws around it", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  e <- sim_fit(d, bootstrap_method = "simulation", keep_replicates = TRUE)
  e0 <- sim_fit(d, bootstrap = FALSE)
  expect_identical(e$bootstrap_method, "simulation")
  expect_equal(e$ind$Mean, e0$ind$Mean)
  th <- e$replicates$estimate
  expect_equal(dim(th), c(nrow(e$ind), 30L))
  expect_equal(e$var$Mean, rowMeans((th - e$ind$Mean)^2))
  expect_equal(e$CI$Lower, apply(th, 1, quantile, 0.025, type = 6, names = FALSE))
  expect_equal(e$CI$Upper, apply(th, 1, quantile, 0.975, type = 6, names = FALSE))
  expect_equal(e$sim_diag$shift$Shift, rowMeans(th) - e$ind$Mean)
  expect_true(all(th >= 0 & th <= 1))
  expect_true(all(e$var$Mean > 0))
  expect_identical(sim_fit(d, bootstrap_method = "simulation", keep_replicates = TRUE)$replicates$estimate, th)
  ## EA term and PSUs
  ea <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy")
  expect_true(ea$sim_diag$ea_term && all(ea$sim_diag$sigma_a2 >= 0))
  expect_false(isTRUE(all.equal(ea$CI, e$CI)))
  d$smp$psu <- d$smp$sub
  expect_identical(sim_fit(d, bootstrap_method = "simulation", psu = "psu")$CI, e$CI)
  expect_true(all(is.finite(sim_fit(d, bootstrap_method = "simulation", transformation = "no")$var$Mean)))
})

test_that("the option's limits are enforced", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  expect_error(sim_fit(d, bootstrap_method = "povmap", ea_noise_var = "vy"), "only with bootstrap_method")
  expect_error(sim_fit(d, bootstrap_method = "simulation", transformation = "log"), "\"no\" and \"arcsin\"")
  expect_error(sim_fit(d, bootstrap_method = "simulation", area_pool = "out_of_fold"), "no residual pools")
  expect_error(sim_fit(d, bootstrap_method = "simulation", gbm_engine = "lightgbm"), "xgboost")
  expect_error(sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "nope"), "column of smp_data")
  d$smp$sub[2] <- d$smp$sub[1]
  expect_error(sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy"), "one sample row per census cell")
})

test_that("the simulation is the default only where the EA term can be built", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  a <- list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop, pop_weights = "npop",
            domains = "dom", sub_domains = "sub", transformation = "arcsin", bootstrap = TRUE, B = 20, L = 10, seed = 11,
            nrounds = 15, max_depth = 2, eta = 0.3, min_child_weight = 1, subsample = 0.6, colsample_bytree = 0.6)
  run <- function(...) { x <- utils::modifyList(a, list(...)); utils::capture.output(r <- do.call(povmap::xgb, x)); r }
  ## with ea_noise_var the default is the simulation
  e <- suppressWarnings(suppressMessages(run(ea_noise_var = "vy")))
  expect_identical(e$bootstrap_method, "simulation")
  expect_identical(e$CI, suppressWarnings(suppressMessages(run(ea_noise_var = "vy", bootstrap_method = "simulation")))$CI)
  ## without it: the out-of-fold bootstrap of earlier versions, with a message
  expect_message(f <- suppressWarnings(run()), "out-of-fold residual bootstrap")
  g <- suppressWarnings(suppressMessages(run(bootstrap_method = "povmap")))
  f$out_call <- g$out_call <- NULL; f$model <- g$model <- NULL
  expect_identical(f, g)
  expect_null(f$bootstrap_method)
  ## calls that do not fit the simulation fall back too
  expect_message(suppressWarnings(run(ea_noise_var = "vy", area_pool = "out_of_fold")), "does not fit it")
  ## no bootstrap: no message
  withr::local_options(povmap.xgb_untuned_message = FALSE)   # about the hyperparameters, not the bootstrap
  expect_no_message(suppressWarnings(run(bootstrap = FALSE)))
})

test_that("xgb() runs without smp_weights, as with weights that are all one", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  d$smp$one <- 1
  ## the default uncertainty (the simulation, with the EA term)
  u <- sim_fit(d, smp_weights = NULL, ea_noise_var = "vy")
  o <- sim_fit(d, smp_weights = "one", ea_noise_var = "vy")
  expect_identical(u$bootstrap_method, "simulation")
  expect_identical(u$CI, o$CI)
  expect_identical(u$var, o$var)
  expect_true(all(is.finite(u$var$Mean) & u$var$Mean > 0))
  ## the simulation without the EA term, and the point estimate
  expect_identical(sim_fit(d, smp_weights = NULL, bootstrap_method = "simulation")$CI,
                   sim_fit(d, smp_weights = "one", bootstrap_method = "simulation")$CI)
  expect_identical(sim_fit(d, smp_weights = NULL, bootstrap = FALSE)$ind,
                   sim_fit(d, smp_weights = "one", bootstrap = FALSE)$ind)
  expect_null(u$out_call$smp_weights)
})

test_that("draws are unconditional by default, and sim_condition = TRUE conditions sampled domains (19 Dec)", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  for (ea in list(NULL, "vy")) {
    u <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = ea, keep_replicates = TRUE)
    u2 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = ea, keep_replicates = TRUE, sim_condition = FALSE)
    c1 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = ea, keep_replicates = TRUE, sim_condition = TRUE)
    expect_identical(u$replicates$estimate, u2$replicates$estimate)
    expect_false(u$sim_diag$condition); expect_true(c1$sim_diag$condition)
    unsampled <- !as.character(u$ind$Domain) %in% d$smp$dom
    expect_true(any(unsampled) && !all(unsampled))
    ## the point estimate and the unsampled domains' draws do not depend on the setting
    expect_equal(u$ind$Mean, c1$ind$Mean)
    expect_identical(u$replicates$estimate[unsampled, ], c1$replicates$estimate[unsampled, ])
    expect_identical(u$CI[unsampled, ], c1$CI[unsampled, ])
    ## the variance components do not depend on it either: they come from the out-of-fold residuals
    expect_identical(u$sim_diag$sigma_u2, c1$sim_diag$sigma_u2)
    expect_identical(u$sim_diag$mu, c1$sim_diag$mu)
    ## sampled domains do
    expect_false(isTRUE(all.equal(u$replicates$estimate[!unsampled, ], c1$replicates$estimate[!unsampled, ])))
    expect_true(all(u$var$Mean > 0))
  }
  expect_error(sim_fit(d, bootstrap_method = "simulation", sim_condition = NA), "sim_condition must be TRUE or FALSE")
  expect_error(sim_fit(d, bootstrap_method = "simulation", sim_detail = "yes"), "sim_detail must be TRUE or FALSE")
})

test_that("sim_detail adds diagnostic detail without changing the draws", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  for (cond in c(FALSE, TRUE)) {
    e <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", sim_condition = cond)
    e1 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", sim_condition = cond, sim_detail = TRUE)
    expect_null(e$sim_diag$detail)
    expect_identical(e1$CI, e$CI)
    det <- e1$sim_diag$detail
    expect_equal(nrow(det$rows), nrow(d$smp)); expect_equal(nrow(det$cells), nrow(d$pop))
    expect_true(all(det$rows$cell %in% det$cells$cell))
    expect_equal(det$rows$s2, d$smp$vy[match(det$rows$cell, d$smp$sub)])
    expect_length(e1$sim_diag$mu, 30L)
    ## the base of the draws is the point fit everywhere when unconditional, and for unsampled cells always
    smp_cell <- det$cells$domain %in% d$smp$dom
    if (!cond) expect_false(any(is.na(det$cells$base)))
    expect_true(all(is.finite(det$cells$base[!smp_cell])))
  }
  b0 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", sim_detail = TRUE)$sim_diag$detail$cells
  b1 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", sim_condition = TRUE, sim_detail = TRUE)$sim_diag$detail$cells
  smp_cell <- b0$domain %in% d$smp$dom
  expect_identical(b0$base[!smp_cell], b1$base[!smp_cell])
  expect_false(isTRUE(all.equal(b0$base[smp_cell], b1$base[smp_cell])))
})

test_that("with n_bag > 1 the draws refresh the first booster only, so they move around Mean as with n_bag = 1", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  e1 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", transformation = "no", n_bag = 1, keep_replicates = TRUE)
  e3 <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", transformation = "no", n_bag = 3, keep_replicates = TRUE)
  expect_false(isTRUE(all.equal(e3$ind$Mean, e1$ind$Mean)))
  expect_equal(e3$replicates$estimate - e3$ind$Mean, e1$replicates$estimate - e1$ind$Mean, tolerance = 1e-10)
  expect_equal(e3$var$Mean, e1$var$Mean, tolerance = 1e-10)
})

test_that("simulation draws are the same on cpus workers, and the EA likelihood's compiled sums equal tapply()", {
  skip_if_not_installed("xgboost")
  ## group sums: tapply(x, f, sum) to the last bit
  set.seed(9); f <- factor(sample(c("b", "a", "c", "d"), 500, TRUE)); X <- cbind(rnorm(500), rexp(500), rnorm(500)^2 * 1e6)
  G <- povmap:::group_sums_cpp(X, as.integer(f), nlevels(f))
  for (j in 1:3) expect_identical(G[, j], as.numeric(tapply(X[, j], f, sum)))
  ## the draws on two workers
  skip_on_cran()
  skip_on_os("windows")
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("povmap"), inherits = FALSE), "povmap is loaded from source")
  d <- make_pool_data()
  a <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", keep_replicates = TRUE, B = 6)
  b <- sim_fit(d, bootstrap_method = "simulation", ea_noise_var = "vy", keep_replicates = TRUE, B = 6, cpus = 2)
  expect_identical(b$replicates$estimate, a$replicates$estimate)
  expect_identical(b$CI, a$CI); expect_identical(b$var, a$var)
})

# Averaged settings (configs with several rows), 31 December 2026.
cfg_sim <- data.frame(nrounds = c(15, 40, 25), max_depth = c(2, 3, 5), eta = c(0.3, 0.1, 0.2), min_child_weight = c(1, 5, 12),
                      lambda = c(1, 0.1, 20), alpha = c(0, 0.2, 0), max_delta_step = c(0, 0.3, 0), subsample = 0.6,
                      colsample_bytree = 0.6, weight = c(0.5, 0.3, 0.2))
cfg_fit <- function(d, configs, ...) {
  a <- utils::modifyList(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop, pop_weights = "npop",
                              domains = "dom", sub_domains = "sub", transformation = "arcsin", bootstrap = TRUE, B = 12, L = 10,
                              seed = 11, ea_noise_var = "vy", bootstrap_method = "simulation", keep_replicates = TRUE,
                              sim_detail = TRUE), list(...))
  a$configs <- configs
  suppressWarnings(suppressMessages(utils::capture.output(res <- do.call(povmap::xgb, a))))
  res
}
draws <- function(r) r$replicates$estimate

test_that("the compiled leaf refresh gives xgboost's predictions", {
  skip_if_not_installed("xgboost")
  set.seed(4); X <- matrix(rnorm(900), 300); y <- X[, 1] + rnorm(300); X2 <- matrix(rnorm(300), 100)
  for (p in list(list(max_depth = 3, eta = 0.3), list(max_depth = 9, eta = 0.1, min_child_weight = 0.5, lambda = 0.01),
                 list(max_depth = 4, eta = 0.2, min_child_weight = 15, alpha = 0.5, max_delta_step = 0.3, subsample = 0.6))) {
    p$nthread <- 1; w0 <- rexp(300)
    b <- xgboost::xgb.train(params = p, data = xgboost::xgb.DMatrix(X, label = y, weight = w0), nrounds = 40, verbose = 0)
    r <- povmap:::.xgb_refresh_ref(b, X, y, w0, p, 40, list(X2, X), 1e9)
    expect_false(is.null(r$cache))
    for (w in list(w0, w0 * tabulate(sample.int(300, 300, TRUE), 300)))
      expect_equal(povmap:::.xgb_refresh_pred(r$cache, y = y, w = w), povmap:::.xgb_refresh_pred(NULL, b, X, y, w, p, 40, list(X2, X)),
                   tolerance = 1e-6)
    ## settings the formula does not cover, and no memory: xgboost does the refresh
    expect_null(povmap:::.xgb_refresh_ref(b, X, y, w0, c(p, objective = "reg:squarederror"), 40, list(X2), 1e9)$cache)
    expect_null(povmap:::.xgb_refresh_ref(b, X, y, w0, p, 40, list(X2), 1000)$cache)
  }
})

test_that("a deep model's leaf positions are stored in two bytes", {
  skip_if_not_installed("xgboost")
  set.seed(5); X <- matrix(rnorm(3000), 1500); y <- rnorm(1500); p <- list(max_depth = 12, eta = 0.3, min_child_weight = 0, lambda = 0, nthread = 1)
  b <- xgboost::xgb.train(params = p, data = xgboost::xgb.DMatrix(X, label = y), nrounds = 3, verbose = 0)
  r <- povmap:::.xgb_refresh_ref(b, X, y, rep(1, 1500), p, 3, list(X), 1e9)
  expect_identical(as.integer(r$cache$bytes), 2L)
  w <- tabulate(sample.int(1500, 1500, TRUE), 1500)
  expect_equal(povmap:::.xgb_refresh_pred(r$cache, y = y, w = w), povmap:::.xgb_refresh_pred(NULL, b, X, y, w, p, 3, list(X)), tolerance = 1e-6)
})

test_that("simulation intervals of averaged settings describe the average", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  one <- lapply(1:3, function(k) cfg_fit(d, cfg_sim[k, ])); w <- cfg_sim$weight
  mix <- function(f) as.numeric(sapply(one, f) %*% w)
  for (nb in c(1, 2)) {
    r <- cfg_fit(d, cfg_sim, n_bag = nb)
    expect_identical(r$bootstrap_method, "simulation")
    ## the point estimate is that of the call without intervals
    expect_equal(r$ind$Mean, cfg_fit(d, cfg_sim, bootstrap = FALSE, ea_noise_var = NULL, bootstrap_method = "povmap", n_bag = nb)$ind$Mean)
    expect_equal(r$var$Mean, rowMeans((draws(r) - r$ind$Mean)^2))
    ## held-out residuals and, without bagging, the centre of the draws are the weighted averages
    expect_equal(r$sim_diag$detail$rows$oof, mix(function(e) e$sim_diag$detail$rows$oof), tolerance = 1e-6)
    if (nb == 1) expect_equal(r$sim_diag$detail$cells$base, mix(function(e) e$sim_diag$detail$cells$base), tolerance = 1e-6)
  }
  ## one configuration, by row or by argument, is the single-setting simulation
  h <- as.list(cfg_sim[1, setdiff(names(cfg_sim), "weight")])
  s <- do.call(cfg_fit, c(list(d, NULL), h))
  expect_identical(draws(one[[1]]), draws(s)); expect_identical(one[[1]]$CI, s$CI)
  ## copies of one configuration average to that configuration
  expect_equal(draws(cfg_fit(d, cfg_sim[c(2, 2), ])), draws(cfg_fit(d, cfg_sim[c(2, 2, 2), ])), tolerance = 1e-10)
  ## a configuration with weight zero takes no part
  z <- transform(cfg_sim, weight = c(0.5, 0.5, 0))
  expect_equal(draws(cfg_fit(d, z)), draws(cfg_fit(d, z[1:2, ])), tolerance = 1e-10)
  expect_identical(cfg_fit(d, transform(cfg_sim[1:2, ], weight = c(1, 0)))$CI, s$CI)
})

test_that("draws of averaged settings do not depend on the compiled refresh, with bagging and conditioning too", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  for (cond in c(FALSE, TRUE)) {
    a <- cfg_fit(d, cfg_sim, sim_condition = cond, n_bag = 2, transformation = "no")
    withr::with_options(list(povmap.xgb_sim_cache_mb = 0), b <- cfg_fit(d, cfg_sim, sim_condition = cond, n_bag = 2, transformation = "no"))
    expect_equal(draws(a), draws(b), tolerance = 1e-6)
    ## bagging moves the centre only, unless sampled domains are conditioned on fold boosters, which have no bags
    b1 <- cfg_fit(d, cfg_sim, sim_condition = cond, n_bag = 1, transformation = "no")
    if (!cond) expect_equal(draws(a) - a$ind$Mean, draws(b1) - b1$ind$Mean, tolerance = 1e-6)
  }
})

test_that("averaged settings use the simulation only on request, and the draws are the same on workers", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  a <- list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop, pop_weights = "npop", domains = "dom",
            sub_domains = "sub", transformation = "arcsin", bootstrap = TRUE, B = 6, L = 10, seed = 11, configs = cfg_sim)
  expect_message(utils::capture.output(f <- suppressWarnings(do.call(povmap::xgb, c(a, ea_noise_var = "vy")))), "only on request")
  utils::capture.output(g <- suppressWarnings(suppressMessages(do.call(povmap::xgb, c(a, bootstrap_method = "povmap")))))
  expect_identical(f$CI, g$CI); expect_identical(f$config_draws, g$config_draws)
  skip_on_cran()
  skip_on_os("windows")
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("povmap"), inherits = FALSE), "povmap is loaded from source")
  expect_identical(draws(cfg_fit(d, cfg_sim, B = 6, cpus = 2)), draws(cfg_fit(d, cfg_sim, B = 6)))
})

test_that("sim_configs = \"one\" refreshes the drawn configuration around the average", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  a <- cfg_fit(d, cfg_sim); o <- cfg_fit(d, cfg_sim, sim_configs = "one")
  expect_null(a$config_draws)
  expect_length(o$config_draws, 12L); expect_true(all(o$config_draws %in% 1:3) && length(unique(o$config_draws)) > 1)
  expect_identical(o$ind, a$ind); expect_identical(o$sim_diag$detail, a$sim_diag$detail)
  expect_false(isTRUE(all.equal(draws(o), draws(a))))
  ## copies of one configuration: refreshing one or all is the same
  same <- cfg_sim[c(3, 3), ]
  expect_equal(draws(cfg_fit(d, same, sim_configs = "one")), draws(cfg_fit(d, same)), tolerance = 1e-10)
  ## the draws of the configurations follow config_seed, and zero weights are never drawn
  expect_false(identical(cfg_fit(d, cfg_sim, sim_configs = "one", config_seed = 5)$config_draws, o$config_draws))
  expect_true(all(cfg_fit(d, transform(cfg_sim, weight = c(0, 0.5, 0.5)), sim_configs = "one")$config_draws %in% 2:3))
})
