# megb(return_replicates = TRUE) (18 Dec 2026) adds the area-by-replicate matrices behind var and CI and changes
# nothing else. The bootstrap replicate estimate is the point estimate minus the replicate's error, which is what the
# Ethiopia pipeline built by wrapping povmap:::mse_megb.

testthat::skip_on_cran()
testthat::skip_if_not_installed("fastmegb")

.rr_data <- function(D = 30, seed = 11) {
  set.seed(seed)
  N_d <- sample(c(1, 2, 3, 20), D, TRUE)
  pop <- data.frame(dom = factor(rep(sprintf("d%02d", seq_len(D)), N_d)))
  pop$ea <- sprintf("e%04d", seq_len(nrow(pop)))
  pop$x1 <- rnorm(nrow(pop)); pop$x2 <- runif(nrow(pop)); pop$w <- rpois(nrow(pop), 100) + 20
  pop$st <- ifelse(as.integer(pop$dom) <= D / 2, "A", "B")
  pop$y <- 0.3 + 0.1 * pop$x1 + rnorm(D, 0, 0.05)[as.integer(pop$dom)] + rnorm(nrow(pop), 0, 0.05)
  s <- unlist(lapply(split(seq_len(nrow(pop)), pop$dom)[1:22], function(i) i[seq_len(min(length(i), 4))]))
  smp <- pop[s, ]
  smp$s2 <- 0.01 / sample(8:15, nrow(smp), TRUE)
  smp$y <- smp$y + rnorm(nrow(smp), 0, sqrt(smp$s2)); smp$wt <- runif(nrow(smp), 0.5, 2)
  list(pop = pop, smp = smp)
}
.rr_fit <- function(M, benchmark = "Mean", benchmark_level = "st", benchmark_target_se = c(A = 0.01, B = 0.01), ...)
  suppressMessages(suppressWarnings(povmap::megb(
  fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt",
  pop_data = M$pop[, c("dom", "ea", "x1", "x2", "w", "st")], pop_weights = "w", domains = "dom",
  mse = TRUE, seed = 5, cv_nfold = 5, tune = FALSE, B = 12, ea_noise_var = "s2", ea_id = "ea",
  benchmark = benchmark, benchmark_level = benchmark_level, benchmark_target_se = benchmark_target_se,
  gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 40), ...)))

test_that("return_replicates adds the replicates and changes nothing else", {
  M <- .rr_data()
  rec <- new.env()
  orig <- utils::getFromNamespace("mse_megb", "povmap")
  keep <- function(...) { r <- orig(...); assign("r", r, envir = rec); r }
  testthat::local_mocked_bindings(mse_megb = keep, .package = "povmap")
  f0 <- .rr_fit(M)
  f1 <- .rr_fit(M, return_replicates = TRUE)
  r  <- rec$r
  expect_null(f0$replicates)
  rp <- f1$replicates
  f1$replicates <- NULL; f1$out_call <- f0$out_call
  # LightGBM boosters are R6 objects with external pointers, never identical across two fits, so the fitted models
  # are compared by their variance components and everything else bit for bit.
  strip <- function(f) { f$model <- NULL; f$megb_model <- f$megb_model[c("ran_eff_sd", "error_sd")]; f }
  expect_identical(strip(f1), strip(f0))
  expect_identical(f1$ind, f0$ind); expect_identical(f1$var, f0$var); expect_identical(f1$CI_bench, f0$CI_bench)

  # The matrices, built as the Ethiopia pipeline builds them from the captured mse_megb() result
  dom <- as.character(r$domains)
  expect_identical(rp$type, "bootstrap"); expect_identical(rp$domains, dom)
  expect_identical(dim(rp$benchmarked), c(length(dom), 12L)); expect_identical(rownames(rp$benchmarked), dom)
  mb <- f0$ind_bench$Mean[match(dom, as.character(f0$ind_bench$Domain))]
  mu <- f0$ind$Mean[match(dom, as.character(f0$ind$Domain))]
  D1 <- mb - (r$tau_b_bench - r$tau_star_orig_bench)
  D0 <- mu - (r$tau_b_orig - r$tau_star_orig_unb)
  expect_identical(unname(rp$benchmarked), unname(D1))
  expect_identical(unname(rp$unbenchmarked), unname(D0))
  expect_identical(unname(rp$boot_bench), unname(r$tau_b_bench))
  expect_identical(unname(rp$truth), unname(r$tau_star_orig_unb))

  # boot and truth give megb()'s var and CI again
  a <- povmap::megb_uncertainty_from_replicates(f0$ind[, c("Domain", "Mean")], rp$boot, rp$truth)
  expect_equal(a$MSE, f0$var$Mean[match(a$Domain, f0$var$Domain)], tolerance = 1e-12)
  expect_equal(a$Lower, f0$CI$Lower[match(a$Domain, f0$CI$Domain)], tolerance = 1e-12)
  b <- povmap::megb_uncertainty_from_replicates(f0$ind_bench[, c("Domain", "Mean")], rp$boot_bench, rp$truth_bench)
  expect_equal(b$MSE, f0$var$Var_bench[match(b$Domain, f0$var$Domain)], tolerance = 1e-12)
  # the MSE is the mean squared deviation of the replicate estimates from the point estimate
  expect_equal(unname(rowMeans((rp$benchmarked - mb)^2)), b$MSE[match(dom, b$Domain)], tolerance = 1e-12)
})

test_that("return_replicates without a benchmark, and its checks", {
  M <- .rr_data()
  f <- .rr_fit(M, benchmark = NULL, benchmark_level = NULL, benchmark_target_se = NULL, return_replicates = TRUE)
  expect_null(f$replicates$benchmarked)
  expect_identical(dim(f$replicates$unbenchmarked), c(30L, 12L))
  expect_error(.rr_fit(M, return_replicates = NA), "return_replicates")
  expect_error(suppressMessages(povmap::megb(fixed = y ~ x1 + x2, smp_data = M$smp, pop_data = M$pop, domains = "dom",
                                             mse = FALSE, tune = FALSE, return_replicates = TRUE)), "needs mse = TRUE")
})
