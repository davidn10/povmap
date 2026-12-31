# xgb(tune = TRUE) and the message of a call that leaves every hyperparameter at its default.

src <- readLines(test_path("test_xgb_oof_pools.R"))
eval(parse(text = src[seq_len(grep("^cfg_b <-", src))]))

tune_call <- function(d, ...) {
  a <- utils::modifyList(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop,
                              pop_weights = "npop", domains = "dom", sub_domains = "sub", transformation = "arcsin",
                              bootstrap = FALSE, B = 4, L = 10, seed = 11), list(...))
  utils::capture.output(res <- suppressWarnings(do.call(povmap::xgb, a)))
  res
}
quiet_call <- function(...) suppressMessages(tune_call(...))
strip <- function(e, more = NULL) { e[c("out_call", "model", "bag_models", more)] <- NULL; e }
small <- list(folds = 3, nround = c(10, 20), max_depth = c(2, 3), colsample_bytree = 0.8, min_child_weight = 5, lambda = 1)
hp <- names(povmap:::.xgb_xgb_defaults())

test_that("the untuned message appears only when every hyperparameter is left at its default", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  expect_message(tune_call(d), "not tuned to this sample")
  expect_message(tune_call(d, nrounds = 100), "names some hyperparameters. The others are max_depth = 4", fixed = TRUE)
  m <- testthat::capture_messages(tune_call(d, learning_rate = 0.2))
  expect_match(paste(m, collapse = ""), "nrounds = 100"); expect_no_match(paste(m, collapse = ""), "[^_]eta = ")
  expect_no_message(do.call(tune_call, c(list(d), povmap:::.XGB_DEFAULT_SET)))
  expect_no_message(tune_call(d, configs = cfg_a))
  expect_message(tune_call(d, transformation = "logistic"), "does not support transformation = \"logistic\"", fixed = TRUE)
  withr::local_options(povmap.xgb_untuned_message = FALSE)
  expect_no_message(tune_call(d))
})

test_that("tune = FALSE is the plain call, and the message uses no random numbers", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  e0 <- quiet_call(d, bootstrap = TRUE)
  expect_identical(strip(quiet_call(d, bootstrap = TRUE, tune = FALSE, tune_args = list())), strip(e0))
  given <- povmap:::.XGB_DEFAULT_SET
  expect_identical(strip(do.call(quiet_call, c(list(d, bootstrap = TRUE), given))), strip(e0))
  expect_false("tune" %in% names(e0))
})

test_that("tune = TRUE gives the estimates of a call with the chosen values, in the point fit and the bootstrap", {
  skip_if_not_installed("xgboost")
  skip_on_cran()
  d <- make_pool_data()
  e <- quiet_call(d, bootstrap = TRUE, n_bag = 2, tune = TRUE, tune_args = small)
  tn <- xgb_tune(y ~ x1 + x2, d$smp, "wt", domains = "dom", transformation = "arcsin", seed = 11, nthread = 1,
                 folds = 3, nround = c(10, 20), max_depth = c(2, 3), colsample_bytree = 0.8, min_child_weight = 5, lambda = 1)
  expect_equal(e$tune$candidates, tn$candidates)
  chosen <- stats::setNames(e$tune[povmap:::.xgb_hp_names], hp)
  e1 <- do.call(quiet_call, c(list(d, bootstrap = TRUE, n_bag = 2), chosen))
  expect_identical(strip(e, "tune"), strip(e1))
  expect_no_message(tune_call(d, tune = TRUE, tune_args = small))
})

test_that("tune = TRUE works without sample weights and with rows dropped by na.rm", {
  skip_if_not_installed("xgboost")
  skip_on_cran()
  d <- make_pool_data()
  d$smp$x1[3] <- NA
  e <- quiet_call(d, smp_weights = NULL, na.rm = TRUE, tune = TRUE, tune_args = small)
  full <- list(smp = d$smp[-3, ], pop = d$pop)
  e1 <- quiet_call(full, smp_weights = NULL, tune = TRUE, tune_args = small)
  expect_identical(e$ind, e1$ind)
  expect_identical(e$tune$candidates, e1$tune$candidates)
})

test_that("tune = TRUE stops for calls it does not fit", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  expect_error(quiet_call(d, tune = NA), "tune must be TRUE or FALSE")
  expect_error(quiet_call(d, tune_args = small), "only with tune = TRUE")
  expect_error(quiet_call(d, tune = TRUE, max_depth = 3), "given: max_depth", fixed = TRUE)
  expect_error(quiet_call(d, tune = TRUE, configs = cfg_a), "configs")
  expect_error(quiet_call(d, tune = TRUE, early_stopping_rounds = 5), "early_stopping_rounds NULL")
  expect_error(quiet_call(d, tune = TRUE, transformation = "logistic"), "supports transformation")
  expect_error(quiet_call(d, tune = TRUE, tune_args = list(5)), "its own name")
  expect_error(quiet_call(d, tune = TRUE, tune_args = list(domains = "sub")), "xgb() sets domains", fixed = TRUE)
  expect_error(quiet_call(d, tune = TRUE, tune_args = list(nrounds = 50)), "not arguments of xgb_tune")
  expect_error(xgb_cv(y ~ x1 + x2, d$smp, "wt", d$pop, "npop", "dom", "sub", tune = TRUE, verbose = FALSE), "does not tune")
  skip_if_not_installed("lightgbm")
  expect_error(quiet_call(d, tune = TRUE, gbm_engine = "lightgbm"), "needs gbm_engine")
})

test_that("tune_args can vary colsample_bynode, and the fit uses the chosen value", {
  skip_if_not_installed("xgboost")
  skip_on_cran()
  d <- make_pool_data()
  e <- quiet_call(d, tune = TRUE, tune_args = c(small[c("folds", "nround", "min_child_weight", "lambda")],
                                                list(max_depth = 2, colsample_bytree = 1, colsample_bynode = 0.5)))
  expect_identical(e$tune$colsample_bynode, 0.5)
  chosen <- stats::setNames(e$tune[povmap:::.xgb_hp_names], hp)
  expect_identical(strip(e, "tune"), strip(do.call(quiet_call, c(list(d), chosen))))
})
