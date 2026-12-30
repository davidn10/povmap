# xgb_tune() with a fold that gets no clusters. Before 1.0.8.9065 the search stopped with an error from xgboost.

ef_data <- function(nd = 8) {
  set.seed(4)
  s <- data.frame(dom = rep(sprintf("%02d", seq_len(nd)), each = 12), x1 = rnorm(12 * nd), x2 = rnorm(12 * nd))
  s$y <- s$x1 + rnorm(nd)[as.integer(s$dom)] + rnorm(12 * nd)
  s
}
ef_tune <- function(s, ...)
  xgb_tune(y ~ x1 + x2, s, domains = "dom", nround = c(10, 20), max_depth = 2, colsample_bytree = 1, min_child_weight = 1,
           lambda = 1, nthread = 1, verbose = FALSE, ...)

test_that("the search uses the folds that have clusters", {
  skip_if_not_installed("xgboost")
  s <- ef_data()
  ## 8 domains in 10 folds, so at least two folds are empty
  expect_message(tn <- ef_tune(s, folds = 10, seed = 1, keep_oof = TRUE), "folds got no clusters")
  used <- ncol(tn$cv_by_fold)
  expect_lt(used, 9)
  expect_identical(sort(unique(tn$fold_assignment$fold)), seq_len(used))
  expect_false(anyNA(tn$cv_by_fold))
  expect_equal(tn$candidates$mse, rowMeans(tn$cv_by_fold))
  expect_identical(tn$nround, tn$candidates$nround[which.min(tn$candidates$mse)])
  expect_false(anyNA(tn$oof$pred))
  expect_identical(tn$oof$folds, used)
  ## the folds are those of the draw, without the empty ones
  set.seed(1); drawn <- sample(1:10, 8, replace = TRUE)
  expect_identical(tn$fold_assignment$fold, match(drawn, sort(unique(drawn))))
})

test_that("early stopping and the overfitting ratio also work with an empty fold", {
  skip_if_not_installed("xgboost")
  s <- ef_data()
  suppressMessages(a <- ef_tune(s, folds = 10, seed = 1, early_stopping_rounds = 3, nrounds_max = 30))
  expect_false(anyNA(a$cv_by_fold))
  suppressMessages(b <- ef_tune(s, folds = 10, seed = 1, overfit_ratio = TRUE))
  expect_false(anyNA(b$overfit$ratio_total))
})

test_that("no message without an empty fold, and a clear error when one fold holds every cluster", {
  skip_if_not_installed("xgboost")
  expect_no_message(tn <- ef_tune(ef_data(), folds = 2, seed = 1))
  expect_identical(ncol(tn$cv_by_fold), 2L)
  expect_error(ef_tune(ef_data(1), folds = 5, seed = 1), "fell into one fold")
})
