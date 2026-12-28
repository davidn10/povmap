# xgb_tune() fits every candidate with its own colsample_bynode. Before 1.0.8.9060 the fits always used 1.

bynode_data <- function() {
  set.seed(3)
  s <- data.frame(dom = rep(sprintf("%02d", 1:20), each = 10), matrix(rnorm(200 * 6), 200, 6, dimnames = list(NULL, paste0("x", 1:6))))
  s$y <- s$x1 + 0.5 * s$x2 + rnorm(20)[as.integer(s$dom)] + rnorm(200)
  s
}
bynode_tune <- function(...)
  xgb_tune(y ~ x1 + x2 + x3 + x4 + x5 + x6, bynode_data(), domains = "dom", folds = 3, nround = 20, max_depth = 3,
           colsample_bytree = 1, min_child_weight = 1, lambda = 1, subsample = 1, seed = 5, verbose = FALSE, nthread = 1, ...)

test_that("candidates that differ only in colsample_bynode get different scores", {
  skip_if_not_installed("xgboost")
  tn <- bynode_tune(colsample_bynode = c(0.4, 1))
  expect_false(isTRUE(all.equal(tn$candidates$mse[1], tn$candidates$mse[2])))
  expect_identical(tn$colsample_bynode, tn$candidates$colsample_bynode[which.min(tn$candidates$mse)])
  ## a candidate of 1 scores as in a search that leaves the argument out
  expect_identical(tn$candidates$mse[tn$candidates$colsample_bynode == 1], bynode_tune()$candidates$mse)
})

test_that("the grid argument and the random search use colsample_bynode too", {
  skip_if_not_installed("xgboost")
  g <- bynode_tune(grid = data.frame(colsample_bynode = c(0.4, 1)))
  expect_gt(length(unique(g$candidates$mse)), 1)
  r <- suppressWarnings(bynode_tune(search = "random", n_iter = 3, bounds = list(colsample_bynode = c(0.2, 1))))
  expect_gt(length(unique(r$candidates$mse)), 1)
})
