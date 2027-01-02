# megb(tune_rule = "shared") (1 Jan 2027): one tuning search for megb() and xgb(), opt-in. See R/tune_shared.R.
testthat::skip_if_not_installed("fastmegb")
testthat::skip_if_not_installed("lightgbm")
ts_data <- function() {
  set.seed(42)
  D <- 30; n_pop <- 25
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", 1:D), each = n_pop)), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  u <- rnorm(D, 0, 0.3)
  pop$y <- 1 + 0.8 * pop$x1 + sin(3 * pop$x1) + u[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.5)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), 8), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
ts_search <- function(what = "megb", args = list(n_iter = 6), cores = 1, seed = 11, d = ts_data()) {
  .tune_shared(d$smp$y, as.matrix(d$smp[c("x1", "x2")]), d$smp$dom, d$smp$wt, spec = .tune_shared_spec(what, args), seed = seed, cores = cores)
}
ts_fit <- function(...) {
  d <- ts_data()
  a <- utils::modifyList(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop[c("dom", "x1", "x2", "w")], pop_weights = "w",
                              domains = "dom", mse = FALSE, seed = 11, tune = TRUE, tune_rule = "shared", tune_cores = 1, gbm_engine = "lightgbm", em_maxit = 3L, cv_nfold = 4L,
                              tune_args = list(n_iter = 4)), list(...))
  suppressMessages(suppressWarnings(do.call(povmap::megb, a)))
}
ts_ok <- function() isTRUE(get0(".keeps_all_rounds", envir = asNamespace("fastmegb"), inherits = FALSE))

test_that("the specification holds the choices and refuses wrong ones", {
  m <- .tune_shared_spec("megb"); x <- .tune_shared_spec("xgb")
  expect_identical(names(m), names(x))
  ## the same in both functions, except for the engine, the covariates of each tree and the runs
  same <- setdiff(names(m), c("engine", "colsample_bytree", "runs"))
  expect_identical(m[same], x[same])
  expect_identical(c(m$max_depth, m$max_settings), c(6, 3))
  expect_identical(.tune_shared_spec("megb", list(max_settings = 5))$max_settings, 5L)
  expect_error(.tune_shared_spec("megb", list(nsettings = 5)), "unknown names")
  expect_error(.tune_shared_spec("megb", list(subsample = 0)), "subsample")
  expect_error(.tune_shared_spec("megb", list(5)), "own name")
})

test_that("the search scores the fixed settings on every fold, respects the choices and leaves the random stream alone", {
  d <- ts_data(); set.seed(1)
  s <- ts_search(d = d)
  after <- stats::runif(1); set.seed(1)
  expect_identical(after, stats::runif(1))
  expect_identical(s$table$type, c(rep("random", 6), "default", "simple"))
  expect_true(all(is.finite(s$table$cv_score[7:8])) && !anyNA(s$area_errors))
  expect_true(all(s$table$subsample == 1) && all(s$table$colsample_bytree == 1))
  expect_lte(nrow(s$configs), 3); expect_equal(sum(s$configs$weight), 1)
  expect_identical(s$configs$cv_score[1], min(s$table$cv_score, na.rm = TRUE))
  expect_false(is.unsorted(s$configs$cv_score))
  ## twice the learning rate and half the rounds in the final fits
  k <- which(s$table$chosen)[1]; i <- which.min(abs(s$configs$cv_score - s$table$cv_score[k]))
  expect_equal(s$configs$eta[i], min(1, 2 * s$table$eta[k])); expect_equal(s$configs$nrounds[i], max(1, round(s$table$nround[k] / 2)))
  ## the score is the squared error of the area means, weighted by sample rows
  e <- s$area_errors[, as.character(k)]
  expect_equal(mean(e * s$areas$n / mean(s$areas$n)), s$table$cv_score[k])
})

test_that("the search gives the same result on one and two cores, for both functions", {
  skip_on_cran()
  for (what in c("megb", "xgb")) {
    a <- ts_search(what); b <- ts_search(what, cores = 2)
    expect_identical(a$configs, b$configs); expect_identical(a$area_errors, b$area_errors)
  }
})

test_that("megb() fits every chosen setting with all its rounds", {
  skip_if_not(ts_ok(), "fastmegb drops rounds")
  f <- ts_fit()
  tu <- f$megb_model$tune; bp <- f$megb_model$megb_fit$bag_params
  expect_identical(tu$rule, "shared"); expect_length(bp, nrow(tu$configs))
  expect_equal(vapply(bp, `[[`, 0, "nrounds"), tu$configs$nrounds)
  for (m in f$megb_model$megb_fit$members) expect_equal(m$best_iter, bp[[m$bag]]$nrounds)
  g <- ts_fit(tune_args = list(n_iter = 4, runs = 2, max_settings = 1))
  expect_length(g$megb_model$megb_fit$bag_params, 2L)
})

test_that("the bootstrap uses every chosen setting, on one and two cores", {
  skip_on_cran()
  skip_if_not(ts_ok(), "fastmegb drops rounds")
  a <- ts_fit(mse = TRUE, B = 4)
  expect_true(all(is.finite(a$var$Mean)) && all(a$var$Mean > 0))
  expect_identical(a$ind, ts_fit()$ind)
  b <- ts_fit(mse = TRUE, B = 4, bootstrap_cores = 2)
  expect_equal(a$var, b$var, tolerance = 1e-12)
  r <- ts_fit(mse = TRUE, B = 2, bootstrap_refit = "full")
  expect_true(all(is.finite(r$var$Mean)) && all(r$var$Mean > 0))
})

test_that("arguments the search decides are refused, and the default does not change", {
  skip_if_not(ts_ok(), "fastmegb drops rounds")
  expect_error(ts_fit(n_bag = 3), "sets n_bag itself")
  expect_error(ts_fit(gradient_params = list(eta = 0.1)), "leave them out of gradient_params")
  expect_error(ts_fit(tune = FALSE), "needs tune = TRUE")
  expect_error(ts_fit(tune_rule = "fastmegb"), "tune_args is used only")
  expect_identical(eval(formals(megb)$tune_rule), "fastmegb")
})
