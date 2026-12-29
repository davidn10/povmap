# Areas whose value in the benchmark column is missing (NA). They belong to no benchmark group, so they keep their estimate, replicates and MSE.
# test-megb-bench-untargeted-group.R covers the other case, a named group without a target. povmap 1.0.8.9062 and earlier stopped with
# "missing value where TRUE/FALSE needed" for logit_raking, which became the default for rates in 1.0.8.9062.
testthat::skip_on_cran()

types <- c("ratio", "ratio_bound", "ratio_complement", "raking", "logit_raking")
na_level <- function(e, g, target, type, bounds = c(0, 1), boundary = "agresti_coull") {
  pop <- data.frame(d = letters[seq_along(e)], g = g, w = c(1, 2, 1, 3, 1, 2)[seq_along(e)])
  smp <- data.frame(d = pop$d, g = g, y = c(.2, .3, .1, .4, .6, .9)[seq_along(e)], s = 1)
  fwk <- list(pop_data = pop, smp_data = smp, domains = "d", pop_weights = "w", smp_weights = "s")
  povmap:::benchmark_xgb_level(list(ind = data.frame(Domain = pop$d, Mean = e)), fwk, y ~ x, target, type, "g", bounds = bounds, boundary = boundary)$Mean_bench
}

test_that("areas without a group keep their estimate, and the others are benchmarked as if those areas were absent", {
  e <- c(.1, .3, .2, .5, .4, -.02); g <- c("A", "A", "B", "B", NA, NA)
  for (ty in types) for (tg in list(c(A = .2, B = .5), c(A = 0, B = .5), c(B = .5), "Mean")) for (bd in c("agresti_coull", "model", "estimated")) {
    b <- na_level(e, g, tg, ty, boundary = bd)
    expect_identical(b[5:6], e[5:6])
    expect_equal(b[1:4], na_level(e[1:4], g[1:4], tg, ty, boundary = bd), tolerance = 1e-12)
    expect_identical(b, na_level(e, factor(g), tg, ty, boundary = bd))
  }
})

na_data <- function(sampled) {
  d <- megb_bench_data(); d$pop$dom <- as.character(d$pop$dom); d$smp$dom <- as.character(d$smp$dom)
  na <- if (sampled) c("d02", "d14") else c("d13", "d14")
  d$pop$reg[d$pop$dom %in% na] <- NA; d$smp$reg[d$smp$dom %in% na] <- NA; d$smp$sw <- 1 + (seq_len(nrow(d$smp)) %% 3)
  d$tg <- vapply(split(d$smp$p, d$smp$reg), mean, 0) * c(1.05, .95, 1.02); d$na <- na; d
}

test_that("megb(): areas without a group keep their estimate and MSE, for every type and kind of target", {
  skip_if_not_installed("fastmegb")
  for (sampled in c(FALSE, TRUE)) { d <- na_data(sampled); for (ty in types) for (bm in list(d$tg, "Mean")) {
    f <- suppressWarnings(suppressMessages(megb(p ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, pop_weights = "w", smp_weights = "sw", domains = "dom",
      transformation = "no", mse = TRUE, B = 4, seed = 5, bootstrap_refit = "lmm_only", tune = FALSE, boot_var_model = "constant",
      gradient_params = list(eta = .3, max_depth = 2, subsample = 1, nrounds = 20), benchmark = bm, benchmark_type = ty, benchmark_level = "reg",
      benchmark_target_se = c(A = .03, B = .03, C = .03))))
    i <- f$ind$Domain %in% d$na; j <- as.character(f$var$Domain) %in% d$na
    expect_equal(f$ind_bench$Mean[i], f$ind$Mean[i]); expect_equal(f$var_bench$Mean[j], f$var$Mean[j])
    expect_true(all(is.finite(f$var_bench$Mean))); expect_false(isTRUE(all.equal(f$ind_bench$Mean[!i], f$ind$Mean[!i])))
  } }
})

test_that("xgb(): areas without a group keep their estimate, with and without perturb_benchmark", {
  for (sampled in c(FALSE, TRUE)) { d <- na_data(sampled); d$pop$ea <- seq_len(nrow(d$pop)); d$smp$ea <- seq_len(nrow(d$smp))
    for (ty in types) for (bm in list(d$tg, "Mean")) for (se in list(NULL, c(A = .03, B = .03, C = .03), "internal")) {
      f <- suppressWarnings(suppressMessages(xgb(p ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, pop_weights = "w", smp_weights = "sw", domains = "dom",
        sub_domains = "ea", transformation = "no", mse = TRUE, B = 4, seed = 5, nrounds = 10, benchmark = bm, benchmark_type = ty, benchmark_level = "reg",
        perturb_benchmark = !is.null(se), benchmark_target_se = if (is.numeric(se)) se)))
      i <- f$ind$Domain %in% d$na
      expect_equal(f$ind$Mean_bench[i], f$ind$Mean[i]); expect_true(all(is.finite(f$var$Var_bench)))
    } }
})

test_that("xgb() still asks for a target for every named group", {
  d <- na_data(FALSE); d$pop$ea <- seq_len(nrow(d$pop)); d$smp$ea <- seq_len(nrow(d$smp))
  expect_error(suppressMessages(xgb(p ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, pop_weights = "w", smp_weights = "sw", domains = "dom", sub_domains = "ea",
    transformation = "no", nrounds = 5, benchmark = d$tg[1:2], benchmark_level = "reg")), "no\\s+target")
})
