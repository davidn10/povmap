# smooth_target_se(): empirical Bayes standard errors of benchmark targets.

make_smp <- function(n_ea, p, seed = 1, y = function(q, n) rbinom(n, 1, q), disp = 6) {
  set.seed(seed)
  ea <- rep(seq_len(sum(n_ea)), each = 10); gr <- rep(seq_along(n_ea), n_ea)
  q <- rbeta(length(gr), p[gr] * disp, (1 - p[gr]) * disp)
  data.frame(st = sprintf("s%02d", gr)[ea], ea = ea, y = y(q[ea], length(ea)))
}
raw_se <- function(d) {
  e <- tapply(d$y, d$ea, mean); s <- tapply(d$st, d$ea, `[`, 1)
  c(tapply(e, s, sd) / sqrt(tapply(e, s, length)))
}
n_ea <- rep(c(3, 4, 6, 10, 20, 30), 3); p <- seq(0.1, 0.5, length.out = 18)

test_that("the result is the weighted average of the two variances, with weights df_eff / (d0 + df_eff)", {
  d <- make_smp(n_ea, p, y = function(q, n) q^2 * 0.9 + 0.05); s <- raw_se(d)
  r <- smooth_target_se(s, d, "y", "st", "ea"); t <- r$table
  expect_identical(names(r$se), names(s)); expect_equal(t$df, n_ea - 1); expect_equal(t$n_eff, n_ea * 10)
  expect_true(is.finite(r$prior$d0))
  expect_equal(t$weight_direct, t$df_eff / (r$prior$d0 + t$df_eff))
  expect_equal(t$se^2, (1 - t$weight_direct) * t$se_formula^2 + t$weight_direct * t$se_direct^2)
  q <- with(r$prior, { ne <- t$n_eff / (sum(t$df * t$n_eff * t$se_direct^2) / sum(t$df * t$estimate * (1 - t$estimate)))
    m <- (ne * t$estimate + k * M) / (ne + k); m * (1 - m) * (ne + k) / (ne + k + 1) })
  expect_equal(t$se_formula^2, r$prior$c * q / t$n_eff)
})

test_that("d0 is the maximum of the marginal likelihood, and is large when variances follow the formula", {
  set.seed(2); G <- 400; df <- rep(c(3, 8, 20), length.out = G); n <- 100; m <- runif(G, 1, 2)
  draw <- function(d0) { v0 <- m^2 / n; s <- if (is.finite(d0)) v0 * d0 / rchisq(G, d0 + 2) else v0; s * rchisq(G, df) / df }
  f <- function(v) povmap:::.smooth_variance(m, v, rep(n, G), df, FALSE)$prior$d0
  expect_gt(f(draw(6)), 4); expect_lt(f(draw(6)), 9); expect_gt(f(draw(Inf)), 60)
})

test_that("smoothing brings the variances closer to the actual ones when EAs are few", {
  set.seed(5); k <- rep(c(3, 5, 8, 15), 5); pr <- runif(20, 0.1, 0.5); err <- replicate(60, {
    L <- lapply(1:20, function(i) rbinom(k[i], 10, rbeta(k[i], pr[i] * 6, (1 - pr[i]) * 6)) / 10)
    m <- sapply(L, mean); v <- sapply(L, var) / k; a <- pr * (1 - pr) * (1 / 10 + 0.9 / 7) / k
    s <- povmap:::.smooth_variance(m, v, k * 10, k - 1, TRUE)$v
    c(mean(log(pmax(v, a / 400) / a)^2), mean(log(s / a)^2)) })
  expect_lt(mean(err[2, ]), mean(err[1, ]) / 4)
})

test_that("groups with one EA and groups at 0 or 1 get the formula value, whatever their own standard error is", {
  d <- make_smp(c(1, n_ea), c(0.3, p)); d$y[d$st == "s05"] <- 0
  s <- raw_se(d); expect_true(is.na(s["s01"])); expect_equal(unname(s["s05"]), 0)
  r <- smooth_target_se(s, d, "y", "st", "ea"); i <- r$table$group %in% c("s01", "s05")
  expect_true(all(r$se > 0)); expect_equal(r$table$se[i], r$table$se_formula[i]); expect_equal(r$table$weight_direct[i], c(0, 0))
  expect_match(r$table$note[i], "formula value")
  s2 <- s; s2["s01"] <- 0.5; s2["s05"] <- 0.04
  expect_identical(smooth_target_se(s2, d, "y", "st", "ea")$se, r$se)
})

test_that("one group is unchanged, and two groups work", {
  d <- make_smp(6, 0.4); s <- raw_se(d)
  expect_equal(smooth_target_se(s, d, "y", "st", "ea")$se, s)
  d <- make_smp(c(4, 9), c(0.3, 0.4)); expect_true(all(is.finite(smooth_target_se(raw_se(d), d, "y", "st", "ea")$se)))
})

test_that("levels: the scale does not matter, and means must be positive", {
  d <- make_smp(n_ea, p); d$y <- exp(d$y + rnorm(nrow(d), 0, 0.3)); s <- raw_se(d)
  a <- smooth_target_se(s, d, "y", "st", "ea"); expect_null(a$prior$k)
  e <- d; e$y <- 1000 * d$y; expect_equal(smooth_target_se(1000 * s, e, "y", "st", "ea")$se, 1000 * a$se, tolerance = 1e-6)
  e$y <- -d$y; expect_error(smooth_target_se(s, e, "y", "st", "ea"), "positive")
})

test_that("strata, weights and EA codes that repeat across strata are counted", {
  d <- make_smp(n_ea, p); d$h <- ifelse(d$ea %% 2 == 0, "u", "r"); d$w <- ifelse(d$h == "u", 1, 3); d$code <- (d$ea + 1) %/% 2
  t <- smooth_target_se(raw_se(d), d, "y", "st", "code", weights = "w", strata = "h")$table
  expect_equal(t$n_ea, n_ea); expect_equal(t$n_strata, rep(2, 18)); expect_equal(t$df, n_ea - 2)
  expect_equal(t$n_eff[1], with(d[d$st == "s01", ], sum(w)^2 / sum(w^2)))
  expect_equal(t$estimate[1], with(d[d$st == "s01", ], weighted.mean(y, w)))
})

test_that("the order of the groups and rows does not matter", {
  d <- make_smp(n_ea, p); s <- raw_se(d); r <- smooth_target_se(s, d, "y", "st", "ea")$se
  set.seed(9); r2 <- smooth_target_se(rev(s), d[sample(nrow(d)), ], "y", "st", "ea")$se
  expect_equal(r2[names(r)], r, tolerance = 1e-6)
})

test_that("input errors", {
  d <- make_smp(n_ea, p); s <- raw_se(d)
  expect_error(smooth_target_se(unname(s), d, "y", "st", "ea"), "named")
  expect_error(smooth_target_se(c(s, zz = 0.1), d, "y", "st", "ea"), "zz")
  expect_error(smooth_target_se(s, d, "y", "st", "psu"), "psu")
  b <- s; b[3] <- NA; expect_error(smooth_target_se(b, d, "y", "st", "ea"), "finite")
  one <- aggregate(y ~ st + ea, d, mean); expect_warning(smooth_target_se(s, one, "y", "st", "ea"), "one row per household")
})

test_that("the result goes into benchmark_target_se of direct()'s own standard errors", {
  d <- make_smp(n_ea, p); d$w <- 1
  f <- direct(y = "y", smp_data = d, smp_domains = "st", weights = "w", threshold = 0.5, var = TRUE, cluster = "ea", na.rm = TRUE)
  s <- setNames(sqrt(f$MSE$Mean), as.character(f$MSE$Domain))
  expect_equal(s[sort(names(s))], raw_se(d)[sort(names(s))], tolerance = 1e-6)
  r <- smooth_target_se(s, d, "y", "st", "ea", weights = "w")
  expect_silent(povmap:::.check_benchmark_se(r$se, "benchmark_target_se", FALSE))
})

test_that("effective degrees of freedom: lower for rare and nearly universal outcomes, df for levels", {
  k <- rep(c(10, 30, 60), 4); d <- make_smp(k, rep(c(0.02, 0.3, 0.45, 0.98), each = 3), seed = 4); s <- raw_se(d)
  r <- smooth_target_se(s, d, "y", "st", "ea"); t <- r$table
  q <- r$prior$c^-1 * t$n_eff * t$se_formula^2; h <- pmax(t$n_eff / (r$prior$c * t$n_ea), 1); g <- pmax(1 - 6 * q, 0) / (q * h)
  expect_equal(t$df_eff, t$df / (1 + g * t$df / (2 * t$n_ea)))
  expect_true(all(t$df_eff[c(3, 12)] < 0.5 * t$df[c(3, 12)])); expect_true(all(t$df_eff[4:9] > 0.8 * t$df[4:9]))
  d1 <- d; d1$y <- 1 - d$y; expect_equal(smooth_target_se(s, d1, "y", "st", "ea")$se, r$se, tolerance = 1e-6)
  d2 <- d; d2$y <- exp(d$y); t2 <- smooth_target_se(raw_se(d2), d2, "y", "st", "ea")$table; expect_equal(t2$df_eff, t2$df)
})

test_that("model_rate: only near a bound it matters much, and a model that says nothing gets little weight", {
  k <- rep(c(5, 10, 20), 7); p0 <- c(rep(0.6, 18), 0.01, 0.01, 0.01); d <- make_smp(k, p0, seed = 8); s <- raw_se(d)
  r0 <- smooth_target_se(s, d, "y", "st", "ea"); nm <- names(s); near <- 19:21
  expect_identical(smooth_target_se(s, d, "y", "st", "ea", model_rate = NULL), r0)
  good <- setNames(p0, nm); r1 <- smooth_target_se(s, d, "y", "st", "ea", model_rate = rev(good))
  expect_true(all(r1$se[near] < 0.8 * r0$se[near])); expect_equal(r1$se[1:18], r0$se[1:18], tolerance = 0.15)
  squeezed <- setNames(plogis(0.35 * qlogis(p0)), nm); r2 <- smooth_target_se(s, d, "y", "st", "ea", model_rate = squeezed)
  expect_gt(r2$prior$slope, r1$prior$slope); expect_true(all(r2$se[near] < 0.9 * r0$se[near]))
  flat <- setNames(rep(0.5, 21), nm); r3 <- smooth_target_se(s, d, "y", "st", "ea", model_rate = flat)
  expect_true(all(is.finite(r3$se) & r3$se > 0)); expect_true(all(c("model_rate", "weight_model") %in% names(r3$table)))
  d1 <- d; d1$y <- 1 - d$y                                       # the same for the complement
  expect_equal(smooth_target_se(s, d1, "y", "st", "ea", model_rate = 1 - squeezed)$se, r2$se, tolerance = 1e-6)
})

test_that("model_rate: a model rate that the group's own data contradict gets little weight", {
  k <- rep(20, 12); p0 <- seq(0.1, 0.8, length.out = 12); d <- make_smp(k, p0, seed = 9); s <- raw_se(d)
  bad <- setNames(p0, names(s)); bad[12] <- 0.01
  t <- smooth_target_se(s, d, "y", "st", "ea", model_rate = bad)$table
  expect_lt(t$weight_model[12], 0.2); expect_gt(mean(t$weight_model[-12]), t$weight_model[12])
})

test_that("model_rate: input errors", {
  d <- make_smp(n_ea, p); s <- raw_se(d); m <- setNames(rep(0.3, length(s)), names(s))
  expect_error(smooth_target_se(s, d, "y", "st", "ea", model_rate = m[-1]), "some groups")
  expect_error(smooth_target_se(s, d, "y", "st", "ea", model_rate = m + 1), "between 0 and 1")
  d$z <- exp(d$y); expect_error(smooth_target_se(s, d, "z", "st", "ea", model_rate = m), "only for an outcome between 0 and 1")
  one <- d[d$st == names(s)[5], ]; expect_equal(unname(smooth_target_se(s[5], one, "y", "st", "ea", model_rate = m)$se), unname(s[5]))
})
