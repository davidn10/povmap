# Tests of the variance estimators of direct() for clustered samples.

# Simulates a two-stage sample. Each domain has m PSUs (or one PSU for the
# first n_single domains) and n households per PSU. The outcome has an
# intra-cluster correlation of rho. The weights differ between PSUs.
sim_two_stage <- function(D = 20, m = 6, n = 8, rho = 0.3, n_single = 0) {
  rows <- vector("list", D)
  for (d in seq_len(D)) {
    md <- if (d <= n_single) 1 else m
    psu <- rep(seq_len(md), each = n)
    u <- rnorm(md, 0, sqrt(rho))[psu]
    rows[[d]] <- data.frame(
      dom = sprintf("d%02d", d),
      psu = paste0("d", d, "_c", psu),
      str = psu %% 2,
      region = if (d %% 2 == 0) "A" else "B",
      y = u + rnorm(length(psu), 0, sqrt(1 - rho)),
      w = 40 + 20 * (psu %% 3)
    )
  }
  do.call(rbind, rows)
}

test_that("The linearized variance equals the survey package", {
  set.seed(1)
  s <- sim_two_stage(D = 5, m = 6, n = 6)
  s$poor <- as.numeric(s$y < 0)
  out <- suppressMessages(direct(y = "y", smp_data = s, smp_domains = "dom",
                                 weights = "w", threshold = 0, var = TRUE,
                                 cluster = "psu", strata = "str", B = 5))
  expect_equal(out$var_method, "linearized")
  des <- survey::svydesign(ids = ~psu, strata = ~interaction(dom, str),
                           weights = ~w, data = s)
  ref <- survey::svyby(~y + poor, ~dom, des, survey::svymean)
  expect_equal(out$MSE$Mean, unname(ref$se.y^2))
  expect_equal(out$MSE$Head_Count, unname(ref$se.poor^2))
})

test_that("The leverage correction reduces to m / (m - 1) for equal shares", {
  set.seed(5)
  s <- sim_two_stage(D = 4, m = 5, n = 6)
  s$w <- 1
  domain <- factor(s$dom)
  cells <- dir_design_cells(domain, s$psu, NULL)
  lev <- dir_linearized_var(s$y, s$w, domain, cells$cell, cells$psu,
                            correction = "leverage")
  std <- dir_linearized_var(s$y, s$w, domain, cells$cell, cells$psu,
                            correction = "standard")
  expect_equal(lev, std)
  # With unequal shares the multipliers make the estimator unbiased for
  # independent PSUs, both without and with strata.
  a <- c(60, 80, 40, 60, 80, 40)
  a <- a / sum(a)
  for (h in list(rep(1, 6), c(1, 1, 1, 2, 2, 2))) {
    g <- dir_leverage_coef(a = a, h = h, fallback = rep(NA, 6))
    C <- diag(6) - outer(h, h, "==") / as.vector(table(h)[h])
    M <- (C %*% (diag(6) - outer(a, rep(1, 6))))^2
    expect_equal(as.vector(crossprod(M, g)), rep(1, 6))
    expect_false(isTRUE(all.equal(g, rep(6 / 5, 6))))
  }
})

test_that("The defaults and the argument checks behave as documented", {
  set.seed(2)
  s <- sim_two_stage(D = 4, m = 3, n = 5, n_single = 1)
  expect_warning(
    out <- direct(y = "y", smp_data = s, smp_domains = "dom", weights = "w",
                  threshold = 0, var = TRUE, B = 3),
    "No cluster")
  expect_equal(out$var_method, "bootstrap")
  expect_silent(
    out <- direct(y = "y", smp_data = s, smp_domains = "dom", weights = "w",
                  threshold = 0, var = TRUE, B = 3,
                  var_method = "bootstrap"))
  expect_error(direct(y = "y", smp_data = s, smp_domains = "dom",
                      weights = "w", threshold = 0, var = TRUE,
                      var_method = "linearized"), "requires the cluster")
  expect_error(direct(y = "y", smp_data = s, smp_domains = "dom",
                      weights = "w", threshold = 0, var = TRUE,
                      cluster = "psu", deff_group = "str"),
               "constant within each domain")

  sm <- suppressMessages(direct(y = "y", smp_data = s, smp_domains = "dom",
                                weights = "w", threshold = 0, var = TRUE,
                                cluster = "psu", B = 3,
                                deff_group = "region"))
  expect_true(all(is.finite(sm$MSE$Mean)))
  expect_true(all(sm$MSE$Mean > 0))
  expect_equal(nrow(sm$deff), 2 * 10)
  mean_deff <- sm$deff[sm$deff$indicator == "Mean", ]
  expect_true(all(is.finite(mean_deff$deff)))
  expect_true(all(is.finite(mean_deff$deff1)))
  # The single PSU domain d01 is in region B. Its variance is its household
  # level variance plus the pooled between PSU variance of region B.
  hh <- s[s$dom == "d01", ]
  z <- hh$w * (hh$y - weighted.mean(hh$y, hh$w)) / sum(hh$w)
  v_hh <- nrow(hh) / (nrow(hh) - 1) * sum(z^2)
  expect_equal(sm$MSE$Mean[1],
               v_hh + mean_deff$between_var[mean_deff$deff_group == "B"])

  na <- suppressMessages(direct(y = "y", smp_data = s, smp_domains = "dom",
                                weights = "w", threshold = 0, var = TRUE,
                                cluster = "psu", B = 3, single_psu = "na"))
  expect_true(is.na(na$MSE$Mean[1]))
  expect_equal(na$MSE$Mean[-1], sm$MSE$Mean[-1])
})

test_that("The pooled between PSU variance falls back to a coarser level", {
  # Six domains with two PSUs each. U - W is 0.02 per unit squared share in
  # zone z1, negative in zone z2, and 0.01 in zone z3. Each zone holds 4 PSUs.
  n_psu <- c(2, 2, 2, 2, 2, 2, 1)
  share_sq <- rep(0.5, 7)
  v_within <- rep(0.01, 7)
  v_clust <- v_within + share_sq * c(0.02, 0.02, -0.01, -0.01, 0.01, 0.01,
                                     NA)
  groups <- data.frame(zone = c("z1", "z1", "z2", "z2", "z3", "z3", "z2"),
                       region = c("A", "A", "A", "A", "B", "B", "A"))
  out <- dir_pooled_between(v_clust, v_within, share_sq, n_psu, groups,
                            min_psu = 4)
  # Zone z1 qualifies. Zone z2 is negative and moves to region A.
  expect_equal(out$level, c("zone", "zone", "region", "region", "zone",
                            "zone", "region"))
  expect_equal(out$pooled[7], (0.02 * 2 - 0.01 * 2) / 4)
  # With a higher minimum, zone z3 and region B are too small, so all
  # domains are pooled.
  out <- dir_pooled_between(v_clust, v_within, share_sq, n_psu, groups,
                            min_psu = 8)
  expect_equal(out$level[5], "all")
  expect_equal(out$pooled[5], (0.02 * 2 - 0.01 * 2 + 0.01 * 2) / 6)
  # If even the value over all domains is negative, it is set to zero.
  out <- dir_pooled_between(v_within - 0.001, v_within, share_sq, n_psu,
                            groups, min_psu = 4)
  expect_equal(out$pooled, rep(0, 7))
  expect_equal(out$level, rep("all", 7))
})

test_that("The Horvitz-Thompson variance of a mean is centered", {
  set.seed(3)
  s <- sim_two_stage(D = 3, m = 4, n = 5, rho = 0)
  s$w <- s$w + 1
  out <- direct(y = "y", smp_data = s, smp_domains = "dom", weights = "w",
                threshold = 0, var = TRUE, HT = TRUE)
  manual <- vapply(split(s, s$dom), function(x) {
    z <- x$y - weighted.mean(x$y, x$w)
    sum(x$w * (x$w - 1) * z^2) / sum(x$w)^2
  }, numeric(1))
  expect_equal(out$MSE$Mean, unname(manual))
})

test_that("The Horvitz-Thompson variance runs with UPSvarApprox methods", {
  skip_if_not_installed("UPSvarApprox")
  set.seed(4)
  s <- sim_two_stage(D = 3, m = 10, n = 1, rho = 0)
  s$w <- s$w + 1
  out <- direct(y = "y", smp_data = s, smp_domains = "dom", weights = "w",
                threshold = 0, var = TRUE, HT = TRUE, HTmethod = "Hajek")
  expect_true(all(is.finite(out$MSE$Mean)))
  expect_true(all(out$MSE$Mean > 0))
  expect_true(all(is.finite(out$MSE$Head_Count)))
})

test_that("Each variance estimator matches the Monte Carlo variance", {
  skip_on_cran()
  set.seed(20261207)
  n_rep <- 200
  D <- 24
  n_single <- 6
  m <- 6
  n <- 8
  rho <- 0.3
  B <- 50
  dom_levels <- sprintf("d%02d", seq_len(D))
  estimators <- getIndicatorList_fixed()[c("mean_wrap", "hcr_wrap")]
  names(estimators) <- c("Mean", "Head_Count")
  keys <- c("est", "lin", "cboot", "naive")
  res <- lapply(names(estimators), function(i) {
    setNames(lapply(keys, function(k) matrix(NA_real_, n_rep, D)), keys)
  })
  names(res) <- names(estimators)

  for (r in seq_len(n_rep)) {
    s <- sim_two_stage(D = D, m = m, n = n, rho = rho, n_single = n_single)
    domain <- factor(s$dom, levels = dom_levels)
    cells <- dir_design_cells(domain = domain, cluster = s$psu,
                              strata = s$str)
    psu_ids <- unique(cells$psu)
    mult_psu <- dir_rescaled_multipliers(
      cells$cell[match(psu_ids, cells$psu)], B)
    multipliers <- list(psu = mult_psu[match(cells$psu, psu_ids), ],
                        household = NULL, within_psu = NULL)
    for (i in names(estimators)) {
      point <- tapply(seq_len(nrow(s)), domain, function(k) {
        estimators[[i]](s$y[k], s$w[k], 0)
      })
      res[[i]]$est[r, ] <- point
      args <- list(direct_estimator = estimators[[i]], indicator_name = i,
                   indicator = list(domain = factor(dom_levels)),
                   y_vec = s$y, weights_vec = s$w, domain = domain,
                   design_cells = cells, single_psu = "smooth",
                   deff_group = rep("all", D), threshold = 0,
                   multipliers = multipliers, X_calib = NULL, totals = NULL,
                   B = B)
      res[[i]]$lin[r, ] <- do.call(
        direct_variance_cluster,
        c(args, var_method = "linearized"))$varByDomain$var
      res[[i]]$cboot[r, ] <- do.call(
        direct_variance_cluster,
        c(args, var_method = "cluster_bootstrap"))$varByDomain$var
      envir <- new.env()
      assign("warnlist", character(), envir = envir)
      res[[i]]$naive[r, ] <- direct_variance(
        direct_estimator = estimators[[i]], indicator_name = i, y = "y",
        weights = "w", smp_data = s, smp_domains = domain, design = NULL,
        indicator = list(domain = factor(dom_levels)), HT = FALSE,
        HTmethod = "Simple", bootType = "naive", B = B, seed = NULL,
        X_calib = NULL, totals = NULL, threshold = 0,
        envir = envir)$varByDomain$var
    }
  }

  multi <- (n_single + 1):D
  single <- seq_len(n_single)
  ratio <- function(x, rows) {
    sum(colMeans(x[[2]][, rows, drop = FALSE], na.rm = TRUE)) /
      sum(apply(x[[1]][, rows, drop = FALSE], 2, var))
  }
  for (i in names(estimators)) {
    x <- res[[i]]
    lin <- ratio(list(x$est, x$lin), multi)
    cboot <- ratio(list(x$est, x$cboot), multi)
    naive <- ratio(list(x$est, x$naive), multi)
    smooth <- ratio(list(x$est, x$lin), single)
    # The linearized variance and the rescaled cluster bootstrap are unbiased
    # for domains with two or more PSUs.
    expect_gt(lin, 0.85)
    expect_lt(lin, 1.15)
    expect_gt(cboot, 0.85)
    expect_lt(cboot, 1.15)
    # The household bootstrap ignores the clustering. Its expected shortfall
    # is about the inverse of the design effect 1 + (n - 1) * rho.
    expect_lt(naive, 0.6)
    # The household variance of a single PSU domain reflects the variation
    # within one PSU only. Adding the pooled between PSU variance makes the
    # smoothed variance close to unbiased.
    expect_gt(smooth, 0.8)
    expect_lt(smooth, 1.2)
  }
})

test_that("The linearized and smoothed variances are unbiased with unequal
          PSU sizes and weights", {
  skip_on_cran()
  set.seed(777)
  D <- 24
  n_single <- 6
  dom_levels <- sprintf("d%02d", seq_len(D))
  # The design is drawn once and held fixed.
  design <- do.call(rbind, lapply(seq_len(D), function(d) {
    md <- if (d <= n_single) 1 else 6
    do.call(rbind, lapply(seq_len(md), function(c) {
      nc <- sample(5:30, 1)
      data.frame(dom = dom_levels[d], psu = paste(d, c),
                 region = if (d %% 2 == 0) "A" else "B",
                 w = runif(1, 40, 120) * runif(nc, 0.5, 1.5))
    }))
  }))
  domain <- factor(design$dom, levels = dom_levels)
  psu_f <- factor(design$psu, levels = unique(design$psu))
  cells <- dir_design_cells(domain, design$psu, NULL)
  group <- ifelse(seq_len(D) %% 2 == 0, "A", "B")
  mean_est <- getIndicatorList_fixed()$mean_wrap
  n_rep <- 400
  rho <- 0.3
  est <- v_lev <- v_std <- matrix(NA_real_, n_rep, D)
  for (r in seq_len(n_rep)) {
    u <- rnorm(nlevels(psu_f), 0, sqrt(rho))[as.integer(psu_f)]
    y <- u + rnorm(nrow(design), 0, sqrt(1 - rho))
    est[r, ] <- tapply(design$w * y, domain, sum) / tapply(design$w, domain,
                                                            sum)
    for (corr in c("leverage", "standard")) {
      v <- direct_variance_cluster(
        direct_estimator = mean_est, indicator_name = "Mean",
        indicator = list(domain = factor(dom_levels)), y_vec = y,
        weights_vec = design$w, domain = domain, design_cells = cells,
        var_method = "linearized", single_psu = "smooth", deff_group = group,
        threshold = 0, multipliers = list(), X_calib = NULL, totals = NULL,
        B = 1, lin_correction = corr,
        smooth_correction = corr)$varByDomain$var
      if (corr == "leverage") v_lev[r, ] <- v else v_std[r, ] <- v
    }
  }
  ratio <- function(v, rows) {
    sum(colMeans(v[, rows])) / sum(apply(est[, rows], 2, var))
  }
  multi <- (n_single + 1):D
  single <- seq_len(n_single)
  # The standard estimator understates the variance when the PSU shares of
  # the domain weight differ. The leverage correction removes this.
  expect_lt(ratio(v_std, multi), 0.95)
  expect_gt(ratio(v_lev, multi), 0.92)
  expect_lt(ratio(v_lev, multi), 1.08)
  expect_gt(ratio(v_lev, single), 0.88)
  expect_lt(ratio(v_lev, single), 1.12)
})

test_that("The Horvitz-Thompson variance matches the Monte Carlo variance
          when households are sampled independently", {
  skip_on_cran()
  set.seed(7)
  n_rep <- 300
  est <- htv <- matrix(NA_real_, n_rep, 10)
  for (r in seq_len(n_rep)) {
    s <- sim_two_stage(D = 10, m = 30, n = 1, rho = 0)
    s$y <- s$y + 5
    out <- direct(y = "y", smp_data = s, smp_domains = "dom", weights = "w",
                  threshold = 5, var = TRUE, HT = TRUE)
    est[r, ] <- out$ind$Mean
    htv[r, ] <- out$MSE$Mean
  }
  ratio <- sum(colMeans(htv)) / sum(apply(est, 2, var))
  expect_gt(ratio, 0.85)
  expect_lt(ratio, 1.15)
})
