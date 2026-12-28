# megb(boot_shared_group = ) (R/megb_shared.R): part of each bootstrap area effect is shared by the areas of a group.

test_that(".megb_shared_reml maximises the REML likelihood of the nested model", {
  set.seed(1); nl <- 15; st <- rep(letters[1:5], each = 3); D <- nl * 4
  lga <- rep(sprintf("l%02d", 1:nl), each = 4); g <- list(lga = lga, st = st[rep(1:nl, each = 4)])
  dom <- sample(D, 150, TRUE); q <- runif(D, 0.6, 1.4); h <- runif(150, 0.7, 1.3); nz <- runif(150, 0.2, 0.4)
  Zl <- outer(dom, unique(lga), function(d, l) q[d] * (lga[d] == l)); Zs <- outer(dom, letters[1:5], function(d, s) q[d] * (g$st[d] == s))
  Zd <- outer(dom, 1:D, function(d, k) q[d] * (d == k))
  r <- 0.2 + drop(Zl %*% rnorm(nl, 0, 0.6) + Zs %*% rnorm(5, 0, 0.8) + Zd %*% rnorm(D, 0, 0.5)) + rnorm(150, 0, sqrt(0.3 * h + nz))
  nll <- function(p) {   # dense version
    V <- p[1] * tcrossprod(Zd) + p[2] * tcrossprod(Zl) + p[3] * tcrossprod(Zs) + diag(p[4] * h + nz)
    Vi <- solve(V); x <- rep(1, 150); a <- sum(Vi); e <- r - sum(Vi %*% r) / a
    0.5 * (as.numeric(determinant(V)$modulus) + log(a) + drop(t(e) %*% Vi %*% e)) }
  f <- povmap:::.megb_shared_reml(r, dom, g, q, nz, h)
  p <- c(f$sigma_u2, f$tau, f$sigma_a2)
  best <- optim(p, nll, method = "L-BFGS-B", lower = c(0, 0, 0, 1e-8))
  expect_lt(nll(p) - best$value, 1e-3)
  expect_equal(povmap:::.megb_shared_reml(rep(0, 150), dom, g, q, nz, h)$tau, c(0, 0))
})

test_that("the shares use the larger total, and the draws keep the total variance", {
  s <- povmap:::.megb_shared_shares
  expect_equal(s(list(tau = 0.3, sigma_u2 = 0), 1), 0.3)          # not 1
  expect_equal(s(list(tau = 0.3, sigma_u2 = 0.7), 0.5), 0.3)
  expect_equal(s(list(tau = 0, sigma_u2 = 0), 0), 0)
  set.seed(2); u0 <- matrix(rnorm(40 * 4000, 0, 0.5), 40); g <- list(st = rep(c("a", "b"), each = 20))
  set.seed(5); u <- povmap:::.megb_shared_draw(u0, g, 0.4, 0.25, 1); x1 <- runif(1); set.seed(5); expect_identical(runif(1), x1)
  expect_equal(mean(apply(u, 1, var)), 0.25, tolerance = 0.03)
  C <- cor(t(u)); expect_equal(mean(C[1:20, 1:20][upper.tri(diag(20))]), 0.4, tolerance = 0.05); expect_lt(abs(mean(C[1:20, 21:40])), 0.05)
  expect_identical(povmap:::.megb_shared_draw(u0, g, 0, 0.25, 1), u0)
})

test_that(".megb_shared_groups checks the columns", {
  P <- data.frame(d = c("a", "a", "b", "c"), s = c("1", "1", "1", "2"), l = c("x", "x", "y", "z"), bad = c("1", "2", "1", "1"), cross = c("p", "p", "q", "p"))
  g <- function(k) povmap:::.megb_shared_groups(P, "d", k)
  expect_null(g(NULL)); expect_identical(names(g(c("s", "l"))), c("l", "s")); expect_identical(g("s")$s, c(a = "1", b = "1", c = "2"))
  expect_error(g("nope"), "name columns"); expect_error(g("bad"), "more than one group"); expect_error(g(c("s", "cross")), "not nested")
})

test_that("megb() changes only the bootstrap, and nothing without the option", {
  skip_on_cran(); skip_if_not_installed("fastmegb"); skip_if_not_installed("lightgbm")
  set.seed(8); D <- 48; P <- data.frame(dom = rep(sprintf("d%02d", 1:D), each = 12)); n <- nrow(P); d <- rep(1:D, each = 12)
  P$st <- sprintf("s%d", (d - 1) %/% 8 + 1); P$ea <- seq_len(n); P$x1 <- rnorm(n); P$x2 <- rnorm(n); P$w <- 1
  P$p <- plogis(-1 + 0.7 * P$x1 + rnorm(6, 0, 0.9)[(d - 1) %/% 8 + 1])
  S <- P[d %% 8 != 0 & rep(1:12, D) <= 5, ]; S$y <- rbinom(nrow(S), 12, S$p) / 12; S$s2 <- mean(S$y * (1 - S$y)) / 11
  tg <- tapply(S$y, S$st, mean); tg <- setNames(as.numeric(tg), names(tg))
  run <- function(group = NULL, ...) { suppressMessages(suppressWarnings(megb(
    y ~ x1 + x2, smp_data = S, pop_data = P[, c("dom", "st", "ea", "x1", "x2", "w")], pop_weights = "w", domains = "dom", mse = TRUE, B = 30, seed = 3,
    tune = FALSE, n_bag = 1, ea_noise_var = "s2", ea_id = "ea", benchmark = tg, benchmark_type = "logit_raking", benchmark_level = "st",
    benchmark_target_se = setNames(rep(0.01, 6), names(tg)), boot_shared_group = group, ...))) }
  a <- run(); b <- run("st")
  expect_identical(b$ind, a$ind); expect_identical(b$ind_bench, a$ind_bench)
  expect_null(a$boot_diag$boot_area_var$shared)
  sh <- b$boot_diag$boot_area_var$shared$share; expect_named(sh, "st"); expect_gt(sh, 0.1); expect_lte(sh, 1)
  expect_lt(mean(b$var_bench$Mean), mean(a$var_bench$Mean))
  expect_error(run("st", boot_var_model = "constant"), "boot_shared_group")
})

test_that("the shared part and the double-count correction work together", {
  skip_on_cran(); skip_if_not_installed("fastmegb"); skip_if_not_installed("lightgbm")
  set.seed(8); D <- 48; P <- data.frame(dom = rep(sprintf("d%02d", 1:D), each = 12)); n <- nrow(P); d <- rep(1:D, each = 12)
  P$st <- sprintf("s%d", (d - 1) %/% 8 + 1); P$ea <- seq_len(n); P$x1 <- rnorm(n); P$x2 <- rnorm(n); P$w <- 1
  P$p <- plogis(-1 + 0.7 * P$x1 + rnorm(6, 0, 0.9)[(d - 1) %/% 8 + 1])
  S <- P[d %% 8 != 0 & rep(1:12, D) <= 5, ]; S$y <- rbinom(nrow(S), 12, S$p) / 12; S$s2 <- mean(S$y * (1 - S$y)) / 11
  run <- function(group = NULL, ...) { o <- options(...); on.exit(options(o)); suppressMessages(suppressWarnings(megb(
    y ~ x1 + x2, smp_data = S, pop_data = P[, c("dom", "st", "ea", "x1", "x2", "w")], pop_weights = "w", domains = "dom", mse = TRUE, B = 30,
    seed = 3, tune = FALSE, n_bag = 1, ea_noise_var = "s2", ea_id = "ea", boot_shared_group = group))) }
  part <- function(x) x$boot_diag$boot_area_var
  shared <- run("st", povmap.boot_refit_correct = FALSE); corr <- run(); both <- run("st")
  expect_identical(both$ind, shared$ind)
  # the shares do not depend on the correction, which takes the refitting variance out of both parts in proportion
  expect_equal(part(both)$shared$share, part(shared)$shared$share)
  expect_gt(part(both)$refit_var$removed_share, 0); expect_null(part(shared)$refit_var)
  expect_lt(mean(both$var$Mean), mean(shared$var$Mean)); expect_false(identical(both$var, corr$var))
  # the district options would count the group twice
  expect_error(run("st", povmap.boot_area_var.district_cap = 0.01), "both draw a shared part")
})

test_that("options(povmap.boot_shared_method) switches the rule, and unset keeps the model-based share", {
  set.seed(4); D <- 60; dom <- rep(1:D, each = 5); g <- list(st = rep(letters[1:6], each = 10)); q <- runif(D, 0.6, 1.4)
  r <- rnorm(6, 0, 0.7)[rep(1:6, each = 10)][dom] + rnorm(D, 0, 0.5)[dom] + rnorm(300, 0, 0.7); nz <- rep(0.1, 300); h <- runif(300, 0.7, 1.3)
  go <- function(m, v = 0.5) povmap:::.megb_shared_fit(r, dom, g, q, nz, h, v, m)
  f0 <- povmap:::.megb_shared_reml(r, dom, g, q, nz, h); f1 <- povmap:::.megb_shared_reml(r, dom, g, rep(1, D), nz, rep(1, 300)); tot <- f1$tau + f1$sigma_u2
  expect_equal(go("model")$share, povmap:::.megb_shared_shares(f0, 0.5)); expect_equal(go("model")$draw_var, 0.5)
  expect_equal(go("share")$share, f1$tau / tot); expect_equal(go("share")$draw_var, 0.5)
  expect_equal(go("state", 2)$share, f1$tau / 2); expect_equal(go("state", 0.01)$share, 1)
  expect_equal(go("total")$share * go("total")$draw_var, f1$tau); expect_equal(go("total")$draw_var, tot)
  expect_identical(povmap:::.megb_shared_method(), "model")
  old <- options(povmap.boot_shared_method = "other"); on.exit(options(old)); expect_error(povmap:::.megb_shared_method(), "must be")
})
