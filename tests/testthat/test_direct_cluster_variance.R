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
  # The single PSU domain d01 is in region B and uses deff1 of region B.
  hh <- s[s$dom == "d01", ]
  z <- hh$w * (hh$y - weighted.mean(hh$y, hh$w)) / sum(hh$w)
  v_hh <- nrow(hh) / (nrow(hh) - 1) * sum(z^2)
  expect_equal(sm$MSE$Mean[1],
               mean_deff$deff1[mean_deff$deff_group == "B"] * v_hh)

  na <- suppressMessages(direct(y = "y", smp_data = s, smp_domains = "dom",
                                weights = "w", threshold = 0, var = TRUE,
                                cluster = "psu", B = 3, single_psu = "na"))
  expect_true(is.na(na$MSE$Mean[1]))
  expect_equal(na$MSE$Mean[-1], sm$MSE$Mean[-1])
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
    # within one PSU only. The multiplier deff1 is the ratio of the clustered
    # variance to the within PSU variance, so it restores the variation
    # between PSUs and the smoothed variance is close to unbiased.
    expect_gt(smooth, 0.8)
    expect_lt(smooth, 1.2)
  }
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
