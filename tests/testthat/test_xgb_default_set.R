# Slow (over 10 seconds). Runs locally and in CI, skipped on CRAN.
testthat::skip_on_cran()

# Default hyperparameters of xgb(): a call that names none uses one set, a call that names some is completed from the
# earlier values. tune = TRUE runs the wide search with early cuts.

src <- readLines(test_path("test_xgb_oof_pools.R")); eval(parse(text = src[seq_len(grep("^cfg_b <-", src))]))
fit <- function(d, ...) {
  a <- utils::modifyList(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop, pop_weights = "npop",
                              domains = "dom", sub_domains = "sub", transformation = "arcsin", bootstrap = FALSE, L = 5, seed = 11),
                         list(...), keep.null = TRUE)
  utils::capture.output(e <- suppressWarnings(suppressMessages(do.call(xgb, a))))
  e[c("out_call", "model", "bag_models")] <- NULL; e
}
earlier <- list(nrounds = 100, max_depth = 4, colsample_bytree = 0.6, colsample_bylevel = 0.6, colsample_bynode = 0.6,
                subsample = 0.6, min_child_weight = 1, eta = 0.3, gamma = 0, max_delta_step = 0, lambda = 1, alpha = 0)
new <- list(nrounds = 518, max_depth = 8, colsample_bytree = 0.749, colsample_bylevel = 1, colsample_bynode = 1,
            subsample = 0.577, min_child_weight = 8.15, eta = 0.0105, gamma = 0, max_delta_step = 0, lambda = 0.0495, alpha = 0)
with_set <- function(d, set, ...) do.call(fit, c(list(d), set, list(...)))

test_that("a call that names no hyperparameter uses the new set, and one that names some keeps the earlier values", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  expect_identical(fit(d), with_set(d, new))
  expect_identical(fit(d, nrounds = NULL, eta = NULL), with_set(d, new))
  expect_identical(fit(d, max_depth = 2), with_set(d, utils::modifyList(earlier, list(max_depth = 2))))
  expect_identical(fit(d, learning_rate = 0.1), with_set(d, earlier, learning_rate = 0.1))
  expect_false(identical(fit(d)$ind, with_set(d, earlier)$ind))
  expect_identical(fit(d, configs = data.frame(max_depth = 2))$ind$Mean, fit(d, max_depth = 2)$ind$Mean)
})

test_that("LightGBM calls keep the earlier values", {
  skip_if_not_installed("xgboost"); skip_if_not_installed("lightgbm")
  d <- make_pool_data()
  expect_identical(fit(d, gbm_engine = "lightgbm")$ind, with_set(d, earlier, gbm_engine = "lightgbm")$ind)
})

test_that("xgb_cv() follows the same rule", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  cv <- function(...) { utils::capture.output(r <- suppressWarnings(suppressMessages(
    xgb_cv(y ~ x1 + x2, d$smp, "wt", d$pop, "npop", "dom", "sub", transformation = "arcsin", folds = 3, L = 5, verbose = FALSE, ...)))); r }
  expect_identical(cv(), do.call(cv, new))
  expect_identical(cv(max_depth = 2), do.call(cv, utils::modifyList(earlier, list(max_depth = 2))))
  expect_error(cv(configs = cfg_a, eta = 0.1), "given: eta", fixed = TRUE)
})

b <- list(eta = c(0.05, 0.3), nround = c(5, 60), max_depth = c(1, 5), min_child_weight = c(1, 20))
search <- function(d, ...) { utils::capture.output(r <- suppressWarnings(xgb_tune(y ~ x1 + x2, d$smp, "wt", domains = "dom",
  transformation = "arcsin", folds = 4, seed = 3, search = "random", n_iter = 10, bounds = b, verbose = FALSE, ...))); r }

test_that("early cuts score the same folds as the full search and drop the worst configurations", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  full <- search(d); cut <- search(d, cuts = c("2" = 0.3, "1" = 0.6))
  expect_identical(cut$candidates[, names(b)], full$candidates[, names(b)])
  seen <- !is.na(cut$cv_by_fold)
  expect_identical(colSums(seen), c(10, 6, 3, 3))
  expect_equal(cut$cv_by_fold[seen], full$cv_by_fold[seen])
  s1 <- order(full$cv_by_fold[, 1])[1:6]; expect_setequal(which(seen[, 2]), s1)
  s2 <- s1[order(rowMeans(full$cv_by_fold[s1, 1:2]))[1:3]]; expect_setequal(which(seen[, 4]), s2)
  expect_identical(which(cut$candidates$rank == 1), s2[which.min(rowMeans(full$cv_by_fold[s2, ]))])
  expect_equal(search(d, cuts = c("1" = 1)), full)
  expect_equal(search(d, cuts = c("1" = 0.6, "2" = 0.3), cpus = 2), cut)
  expect_true(nrow(xgb_top_configs(cut)) <= 3)
})

test_that("cuts are checked", {
  skip_if_not_installed("xgboost")
  d <- make_pool_data()
  for (x in list(0.5, c("1" = 0), c("1" = 1.2), c(a = 0.5), c("0" = 0.5), c("1" = 0.5, "1" = 0.4), c("1.5" = 0.5)))
    expect_error(search(d, cuts = x), "cuts must be shares")
  expect_error(search(d, cuts = c("1" = 0.5), keep_oof = TRUE), "keep_oof")
})

test_that("tune = TRUE runs the wide search unless tune_args makes its own", {
  skip_if_not_installed("xgboost")
  ts <- povmap:::.xgb_tune_search
  expect_identical(ts(list()), list(search = "random", n_iter = 50, cuts = c("1" = 0.66, "2" = 0.4, "5" = 0.2)))
  expect_identical(ts(list(n_iter = 8, folds = 3))[c("n_iter", "search")], list(n_iter = 8, search = "random"))
  expect_null(ts(list(keep_oof = TRUE))$cuts)
  for (x in list(list(max_depth = 2:3), list(search = "grid"), list(grid = data.frame(eta = 0.1)))) expect_identical(ts(x), x)
  d <- make_pool_data()
  e <- fit(d, tune = TRUE, tune_args = list(folds = 4, n_iter = 10, bounds = b, seed = 3))
  expect_equal(e$tune$cv_by_fold, search(d, cuts = povmap:::.XGB_TUNE_CUTS)$cv_by_fold)
  expect_identical(e$tune$search, "random")
})
