# ea_noise_variance(): the pooled sampling-noise variance s_j^2 for ea_noise_var.

fake <- utils::read.csv(test_path("fixtures", "ea_noise_households.csv"))   # invented households, see make_ea_noise_households.R

# The definition written out EA by EA, separately from the package's code.
by_hand <- function(ea, w, y, m = rep(1, length(y))) {
  u <- unique(ea); n <- v <- numeric(length(u))
  for (j in seq_along(u)) {
    i <- which(ea == u[j]); n[j] <- length(i)
    yb <- sum(w[i] * y[i]) / sum(w[i] * m[i])
    v[j] <- n[j] / (n[j] - 1) * sum((w[i] * (y[i] - yb * m[i]))^2) / sum(w[i] * m[i])^2
  }
  k <- n >= 2
  unit <- sum((n[k] - 1) * n[k] * v[k]) / sum(n[k] - 1)
  list(ea = u, n = n, v = v, unit = unit, s2 = unit / n)
}

test_that("a small example worked out by hand", {
  # EA a: mean 1/2, v = 2 * (1/4 + 1/4) / 4 = 1/4. EA b: weights 1, 1, 2, mean 1/2,
  # v = 3/2 * (1/4 + 1/4 + 4 * 0) / 16 = 3/64. EA c has one household.
  d <- data.frame(ea = c("a", "a", "b", "b", "b", "c"), w = c(1, 1, 1, 1, 2, 5), y = c(0, 1, 0, 1, 0.5, 1))
  unit <- (1 * 2 * 1 / 4 + 2 * 3 * 3 / 64) / 3
  r <- ea_noise_variance(d, "ea", "w", "y")
  expect_identical(names(r), c("ea", "n_households", "direct", "s2"))
  expect_equal(r$ea, c("a", "b", "c")); expect_equal(r$n_households, c(2, 3, 1)); expect_equal(r$direct, c(.5, .5, 1))
  expect_equal(r$s2, unit / c(2, 3, 1))
  expect_equal(attr(r, "pooled_unit_var"), unit)
})

test_that("household and person outcomes follow the definition", {
  h <- by_hand(fake$ea, fake$weight, fake$y)
  r <- ea_noise_variance(fake, "ea", "weight", "y")
  expect_equal(r$ea, h$ea); expect_equal(r$n_households, h$n); expect_equal(r$s2, h$s2)

  f <- fake[fake$persons > 0, ]
  expect_lt(nrow(f), nrow(fake))
  p <- by_hand(f$ea, f$weight, f$count, f$persons)
  expect_message(r <- ea_noise_variance(fake, "ea", "weight", count = "count", persons = "persons"), "left out")
  expect_equal(r$ea, p$ea); expect_equal(r$n_households, p$n); expect_equal(r$s2, p$s2)
})

test_that("s2 on the invented households equals the values from Colombia's own code", {
  # Computed outside povmap, with the s2 code of the Colombia project's run_xgb_lin.R, on ea_noise_households.csv.
  # The households are invented, so these values describe no survey.
  hh <- c(0.169232563881317, 0.169232563881317, 0.0846162819406586, 0.0846162819406586, 0.0564108546271058,
          0.0423081409703293, 0.0338465127762635, 0.0338465127762635, 0.0282054273135529, 0.0241760805544739,
          0.0211540704851647, 0.0211540704851647)
  pers <- c(0.0287546700413961, 0.0287546700413961, 0.0143773350206981, 0.0143773350206981, 0.0095848900137987,
            0.00718866751034903, 0.00575093400827922, 0.00575093400827922, 0.00479244500689935, 0.00479244500689935,
            0.00359433375517451, 0.00359433375517451)
  r <- ea_noise_variance(fake, "ea", "weight", "y")
  expect_equal(r$ea, sprintf("E%02d", 1:12))
  expect_equal(r$s2, hh, tolerance = 1e-13)
  r <- suppressMessages(ea_noise_variance(fake, "ea", "weight", count = "count", persons = "persons"))
  expect_equal(r$ea, sprintf("E%02d", 1:12))
  expect_equal(r$s2, pers, tolerance = 1e-13)
})

test_that("equal weights give the usual pooled variance, and the scale of the weights does not matter", {
  r <- ea_noise_variance(fake, "ea", y = "y")
  expect_equal(attr(r, "pooled_unit_var"), summary(stats::lm(y ~ ea, fake))$sigma^2)
  fake$w10 <- 10 * fake$weight
  expect_equal(ea_noise_variance(fake, "ea", "w10", "y")$s2, ea_noise_variance(fake, "ea", "weight", "y")$s2)
  # one person per household is the household formula
  fake$one <- 1
  expect_equal(ea_noise_variance(fake, "ea", "weight", count = "y", persons = "one")$s2,
               ea_noise_variance(fake, "ea", "weight", "y")$s2)
})

test_that("arcsin: 1 / (4 n) for a 0/1 household outcome with equal weights, the pooled ratio otherwise", {
  r <- ea_noise_variance(fake, "ea", y = "y", transformation = "arcsin")
  expect_equal(r$s2, 1 / (4 * r$n_households))
  h <- by_hand(fake$ea, fake$weight, fake$y); k <- h$n >= 2
  raw <- ea_noise_variance(fake, "ea", "weight", "y")
  p <- raw$direct
  unit <- sum(((h$n - 1) * h$n * h$v)[k]) / (4 * sum(((h$n - 1) * (p * (1 - p) + h$v))[k]))
  r <- ea_noise_variance(fake, "ea", "weight", "y", transformation = "arcsin")
  expect_equal(r$s2, unit / h$n)
  expect_equal(r$direct, p)
  fake$income <- 100 * fake$weight
  expect_error(ea_noise_variance(fake, "ea", y = "income", transformation = "arcsin"), "between 0 and 1")
})

test_that("rows left out, EAs without usable households (no row, so no missing s2) and samples that cannot be used", {
  d <- data.frame(ea = c(7, 7, 7, 3, 3, 5), w = c(1, 1, 0, 1, 1, 1), y = c(0, 1, 1, 1, 0, NA))
  expect_message(r <- ea_noise_variance(d, "ea", "w", "y"), "2 of 6 households.*1 of 3 EAs")
  expect_equal(r$ea, c(7, 3)); expect_equal(r$n_households, c(2, 2)); expect_equal(r$s2, c(.25, .25))
  one <- data.frame(ea = 1:3, y = c(0, 1, 1))
  expect_error(ea_noise_variance(one, "ea", y = "y"), "two or more")
  expect_warning(r <- ea_noise_variance(data.frame(ea = c(1, 1), y = 1), "ea", y = "y"), "does not vary")
  expect_equal(r$s2, 0)
  expect_error(ea_noise_variance(d, "ea", "w"), "Give y")
  expect_error(ea_noise_variance(d, "ea", "w", count = "y"), "count and persons")
  expect_error(ea_noise_variance(d, "nope", "w", "y"), "ea_id")
  expect_error(ea_noise_variance(transform(d, w = -w), "ea", "w", "y"), "non-negative")
  expect_error(ea_noise_variance(transform(d, w = NA_real_), "ea", "w", "y"), "missing")
})

test_that("the column goes straight into xgb()'s simulation intervals", {
  skip_if_not_installed("xgboost")
  set.seed(4)
  pop <- data.frame(ea = sprintf("e%03d", 1:120), dom = rep(sprintf("d%02d", 1:20), each = 6), x = rnorm(120), size = 50)
  smp <- pop[seq(3, 120, by = 3), ]
  hh <- data.frame(ea = rep(smp$ea, each = 6))
  hh$y <- rbinom(nrow(hh), 1, stats::plogis(smp$x[match(hh$ea, smp$ea)]))
  s2 <- ea_noise_variance(hh, "ea", y = "y")
  smp <- merge(smp, s2, by = "ea"); smp$wt <- smp$n_households
  utils::capture.output(fit <- suppressWarnings(suppressMessages(
    xgb(direct ~ x, smp_data = smp, smp_weights = "wt", pop_data = pop, pop_weights = "size", domains = "dom",
        sub_domains = "ea", transformation = "no", bootstrap = TRUE, B = 10, seed = 1, nrounds = 5, max_depth = 2,
        ea_noise_var = "s2", sim_detail = TRUE))))
  expect_identical(fit$bootstrap_method, "simulation")     # the default takes it, without a fallback
  expect_equal(sort(fit$sim_diag$detail$rows$s2), sort(smp$s2))
})
