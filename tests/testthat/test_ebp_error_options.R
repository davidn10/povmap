# Error and uncertainty options of ebp() (ebp_error_options.R). Synthetic data only.
# Gate 1 (defaults reproduce the build before the options) is checked against a fixture made on d93a146.

fixture <- test_path("fixtures", "ebp_gls_defaults_d93a146.rds")
dat <- ebp_opts_data()

test_that("gate 1: the defaults reproduce the build before the options, and the gate can fail", {
  skip_if_not(file.exists(fixture))
  ref <- readRDS(fixture)
  r <- ebp_opts_run(dat, MSE = TRUE, B = 5)
  expect_identical(r$ind, ref$ind)
  expect_identical(r$MSE, ref$MSE)
  ## The same comparison fails when the draws change, so the gate is not vacuous.
  r_other <- ebp_opts_run(dat, MSE = TRUE, B = 5, household_errors = "empirical")
  expect_gt(max(abs(as.matrix(r_other$ind[, -1]) - as.matrix(ref$ind[, -1]))), 5e-4)
})

test_that("the empirical pool is centered within area and rescaled to sigma_e2", {
  r <- ebp_opts_run(dat, household_errors = "empirical")
  pool <- r$model_par$ebp_aux$pool
  w <- r$framework$smp_data$w
  area <- r$framework$smp_domains_vec
  expect_length(pool, nrow(dat$smp))
  expect_lt(max(abs(tapply(w * pool, area, sum))), 1e-10)
  expect_equal(sum(w * pool^2) / sum(w), r$model_par$sigmae2est, tolerance = 1e-12)
})

test_that("explicit defaults equal the defaults, and options are reported", {
  r0 <- ebp_opts_run(dat)
  r1 <- ebp_opts_run(dat, household_errors = "normal", area_effects = "normal",
                     draw_coefficients = FALSE, uncertainty = "bootstrap")
  expect_identical(r0$ind, r1$ind)
  expect_false(r0$error_options$draw_coefficients)
  expect_null(r0$model_par$ebp_aux)
})

test_that("coefficient draws give the same results with and without the census design-matrix cache", {
  r1 <- ebp_opts_run(dat, draw_coefficients = TRUE)
  op <- options(povmap.X_pop_cache = FALSE); on.exit(options(op))
  r2 <- ebp_opts_run(dat, draw_coefficients = TRUE)
  expect_equal(r1$ind, r2$ind, tolerance = 1e-12)
})

test_that("simulation uncertainty is the variance across the L populations", {
  r <- ebp_opts_run(dat, L = 30, MSE = TRUE, uncertainty = "simulation", household_errors = "empirical")
  expect_true(r$error_options$draw_coefficients)
  expect_equal(dim(r$MSE), dim(r$ind))
  expect_identical(r$MSE$Domain, r$ind$Domain)
  m <- as.matrix(r$MSE[, -1])
  expect_true(all(is.finite(m)) && all(m >= 0))
  expect_null(attr(r$ind, "simulation_var"))
})

test_that("simulation without coefficient draws warns", {
  expect_warning(ebp_opts_run(dat, MSE = TRUE, uncertainty = "simulation", draw_coefficients = FALSE),
                 "understated")
})

test_that("the bootstrap runs under empirical household errors", {
  r <- ebp_opts_run(dat, MSE = TRUE, B = 3, household_errors = "empirical", draw_coefficients = TRUE)
  m <- as.matrix(r$MSE[, -1])
  expect_true(all(is.finite(m)) && all(m >= 0))
})

test_that("options outside the GLS one-fold path are refused", {
  expect_error(ebp_error_options(household_errors = "empirical", weights_type = "nlme"), "gls")
  expect_error(ebp_error_options(household_errors = "empirical", weights_type = "gls", L = 0), "L > 0")
  expect_error(ebp_error_options(draw_coefficients = TRUE, weights_type = "gls", smp_subdomains = "s"),
               "one-fold")
  expect_error(ebp_error_options(household_errors = "bootstrap"), "household_errors")
  expect_error(ebp_error_options(max_components = 7), "max_components")
  expect_error(ebp_error_options(area_effects = "mixture"), "not available")
  expect_error(ebp_error_options(uncertainty = "simulation", MSE = TRUE, weights_type = "gls",
                                 benchmark = "Mean"), "benchmark")
  expect_false(ebp_error_options()$active)
})
