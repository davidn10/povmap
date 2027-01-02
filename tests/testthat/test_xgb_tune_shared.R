# xgb(tune_rule = "shared") (1 Jan 2027): the search of megb(tune_rule = "shared"), see R/tune_shared.R and test-megb-tune-shared.R.
xs_data <- function() {
  set.seed(42)
  D <- 30; n_pop <- 25
  pop <- data.frame(dom = rep(sprintf("d%02d", 1:D), each = n_pop), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  pop$id <- seq_len(nrow(pop)); u <- rnorm(D, 0, 0.3)
  pop$y <- 1 + 0.8 * pop$x1 + sin(3 * pop$x1) + u[as.integer(factor(pop$dom))] + rnorm(nrow(pop), 0, 0.5)
  smp <- do.call(rbind, lapply(split(pop, pop$dom)[1:24], function(d) d[sample(nrow(d), 8), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2); smp$s2 <- 0.05
  list(pop = pop, smp = smp)
}
xs_fit <- function(...) {
  d <- xs_data()
  a <- utils::modifyList(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop[c("dom", "id", "x1", "x2", "w")], pop_weights = "w",
                              domains = "dom", sub_domains = "id", transformation = "no", seed = 11, gbm_engine = "xgboost", bootstrap = FALSE), list(...))
  suppressMessages(suppressWarnings(do.call(povmap::xgb, a)))
}
xs_args <- list(n_iter = 4, max_settings = 2, runs = 2)

test_that("the shared search feeds the averaged settings to xgb()", {
  f <- xs_fit(tune = TRUE, tune_rule = "shared", tune_args = xs_args)
  expect_identical(f$tune$rule, "shared")
  expect_lte(nrow(f$configs), 2); expect_equal(sum(f$configs$weight), 1)
  expect_true(all(f$tune$table$subsample == 1) && all(f$tune$table$colsample_bytree == 0.75) && all(f$tune$table$max_depth[1:4] == 6))
  ## the same as a call that is given the chosen settings
  g <- xs_fit(configs = f$tune$configs[c("nrounds", "max_depth", "colsample_bytree", "colsample_bylevel", "colsample_bynode", "subsample",
                                         "min_child_weight", "eta", "gamma", "max_delta_step", "lambda", "alpha", "weight")], n_bag = 2)
  expect_equal(f$ind$Mean, g$ind$Mean)
})

test_that("simulation intervals are the default where they fit, and describe the average", {
  skip_on_cran()
  f <- xs_fit(tune = TRUE, tune_rule = "shared", tune_args = xs_args, bootstrap = TRUE, ea_noise_var = "s2", B = 6)
  expect_identical(f$bootstrap_method, "simulation")
  expect_true(all(is.finite(f$var$Mean)) && all(f$CI$Lower <= f$CI$Upper))
  expect_equal(f$ind$Mean, xs_fit(tune = TRUE, tune_rule = "shared", tune_args = xs_args)$ind$Mean)
})

test_that("arguments the search decides are refused, and the default does not change", {
  expect_error(xs_fit(tune_rule = "shared"), "needs tune = TRUE")
  expect_error(xs_fit(tune = TRUE, tune_rule = "shared", n_bag = 3), "sets n_bag itself")
  expect_error(xs_fit(tune = TRUE, tune_rule = "shared", eta = 0.1), "leave them out")
  expect_error(xs_fit(tune = TRUE, tune_rule = "shared", tune_args = list(folds = 5)), "unknown names")
  expect_identical(eval(formals(xgb)$tune_rule)[1], "best")
})

test_that("a single setting of the shared search uses the compiled refresh, with the same draws as xgboost's refresh", {
  skip_on_cran()
  one <- utils::modifyList(xs_args, list(max_settings = 1))
  f <- function() xs_fit(tune = TRUE, tune_rule = "shared", tune_args = one, bootstrap = TRUE, ea_noise_var = "s2", B = 6)
  a <- f(); expect_identical(nrow(a$configs), 1L)
  withr::with_options(list(povmap.xgb_sim_cache_mb = 0), b <- f())
  expect_equal(a$var$Mean, b$var$Mean, tolerance = 1e-6); expect_equal(a$CI, b$CI, tolerance = 1e-6)
})
