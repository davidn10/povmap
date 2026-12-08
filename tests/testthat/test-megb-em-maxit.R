# Slow (over 10 seconds). Runs locally and in CI, skipped on CRAN.
testthat::skip_on_cran()

# em_maxit / em_tol: the EM cap and stopping tolerance are arguments. em_maxit defaults to 25.
# em_tol defaults to NULL, which leaves fastmegb's own default in place with the xgboost
# engine and uses .megb_em_error_tolerance in povmap's own (relative-change) EM loops.
test_that("the defaults are the earlier cap and fastmegb's own tolerance", {
  expect_identical(formals(megb)$em_maxit, povmap:::.megb_em_max_iterations)
  expect_null(formals(megb)$em_tol)
  expect_identical(povmap:::.megb_em_error_tolerance, 1e-04)
})

test_that("em_tol = NULL leaves fastmegb's default tolerance, and a number is passed on", {
  skip_if_not_installed("fastmegb")
  ctl <- function(tol) povmap:::.megb_control("domain", TRUE, 10L, FALSE, 25L, tol, "plateau", "average")
  expect_identical(ctl(NULL)$em_tol, fastmegb::megb_control()$em_tol)
  expect_identical(ctl(3e-4)$em_tol, 3e-4)
})

test_that("gradient_params = NULL uses fastmegb's default parameters with xgboost", {
  skip_if_not_installed("fastmegb")
  cfg <- megb_bench_cfgs$log_ratio
  m <- suppressMessages(megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL,
                                       gradient_params = NULL, em_maxit = 2L))
  expect_identical(m$megb_model$gradient_params, fastmegb::megb_params())
})

n_it <- function(m) m$megb_model$iterations_used

test_that("em_maxit sets the number of EM iterations (point fit and with the bootstrap)", {
  skip_if_not_installed("fastmegb")
  cfg <- megb_bench_cfgs$log_ratio
  for (k in c(2L, 4L)) {
    m <- megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL, em_maxit = k)
    expect_identical(as.integer(n_it(m)), k)
  }
  m <- megb_bench_run(cfg, B = 3, em_maxit = 3L)
  expect_identical(as.integer(n_it(m)), 3L)
})

test_that("em_tol stops the EM early when the log-likelihood change is below it", {
  skip_if_not_installed("fastmegb")
  cfg <- megb_bench_cfgs$log_ratio
  m <- megb_bench_run(cfg, mse = FALSE, benchmark = NULL, benchmark_level = NULL, em_maxit = 12L, em_tol = 1e6)
  expect_lt(as.integer(n_it(m)), 12L)
})

test_that("em_maxit and em_tol are validated", {
  cfg <- megb_bench_cfgs$log_ratio
  for (bad in list(0, -1, 2.5, NA, "a", c(5, 6))) expect_error(megb_bench_run(cfg, em_maxit = bad), "em_maxit must be a whole number")
  for (bad in list(0, -1, NA, "a", c(1e-4, 1e-3))) expect_error(megb_bench_run(cfg, em_tol = bad), "em_tol must be a positive number")
})
