# Ratio benchmarking and raking inside the valid range of the area mean (benchmark_xgb_level(bounds = )).

bl <- function(e, target, type, bounds, w = c(1, 2, 1, 3, 1)) {
  pop <- data.frame(d = letters[1:5], g = c("A", "A", "A", "B", "B"), w = w)
  fwk <- list(pop_data = pop, smp_data = data.frame(d = "a", g = "A", y = 0, s = 1), domains = "d", pop_weights = "w", smp_weights = "s")
  povmap:::benchmark_xgb_level(list(ind = data.frame(Domain = pop$d, Mean = e)), fwk, y ~ x, target, type, "g", bounds = bounds)
}
gm <- function(x, i, w = c(1, 2, 1, 3, 1)) sum(x[i] * w[i]) / sum(w[i])

test_that("the ratio takes clipped estimates, so a group mean near or below 0 stays harmless", {
  tg <- c(A = .01, B = .2); e <- c(.03, -.01502, .00002, .1, .3)     # mean of group A is about -5e-6
  old <- bl(e, tg, "ratio", NULL)$Mean_bench
  expect_gt(max(abs(old[1:3])), 10)
  new <- bl(e, tg, "ratio", c(0, 1))
  expect_identical(new$Mean, e)                                       # the unbenchmarked column is the input
  expect_true(all(new$Mean_bench[1:3] >= 0 & new$Mean_bench[1:3] <= .04))     # at most target / population share
  expect_equal(gm(new$Mean_bench, 1:3), .01); expect_equal(new$Mean_bench[4:5], old[4:5])
  expect_equal(bl(c(-.1, -.2, 0, .1, .3), tg, "ratio", c(0, 1))$Mean_bench[1:3], rep(.01, 3))
  expect_equal(bl(c(1.1, 1.2, 1, .1, .3), c(A = .9, B = .2), "ratio_complement", c(0, 1))$Mean_bench[1:3], rep(.9, 3))
})

test_that("estimates inside the range, and groups without a target, are as before", {
  e <- c(.03, .01, .02, .1, .3)
  for (ty in c("ratio", "ratio_bound", "ratio_complement", "logit_raking"))
    expect_identical(bl(e, c(A = .01, B = .2), ty, c(0, 1)), bl(e, c(A = .01, B = .2), ty, NULL))
  e[1] <- -.01
  for (ty in c("ratio", "raking")) expect_identical(bl(e, c(B = .2), ty, c(0, 1))$Mean_bench[1:3], e[1:3])
})

test_that("raking shifts a group by one amount and meets the target inside the range", {
  e <- c(.03, -.02, .02, .1, .3); tg <- c(A = .004, B = .2)
  expect_equal(bl(e, tg, "raking", NULL)$Mean_bench - e, rep(c(tg[["A"]] - gm(e, 1:3), tg[["B"]] - gm(e, 4:5)), c(3, 2)))
  b <- bl(e, tg, "raking", c(0, 1))$Mean_bench
  expect_true(all(b >= 0)); expect_equal(gm(b, 1:3), .004); expect_equal(b[1] - b[3], .01)
  hi <- bl(c(.99, .5, .9, .1, .3), c(A = .95, B = .2), "raking", c(0, 1))$Mean_bench
  expect_equal(gm(hi, 1:3), .95); expect_equal(hi[c(1, 3)], c(1, 1))
  expect_equal(bl(e, c(A = 0, B = 1), "raking", c(0, 1))$Mean_bench, c(0, 0, 0, 1, 1))
})

test_that("megb(): the unbenchmarked results do not depend on the benchmark type, and raking meets its targets", {
  cfg <- list(f = p ~ x1 + x2, tr = "no", bt = "ratio"); f <- lapply(c("ratio", "raking"), function(b) { cfg$bt <- b; megb_bench_run(cfg) })
  expect_identical(f[[1]]$ind$Mean, f[[2]]$ind$Mean); expect_identical(f[[1]]$var$Mean, f[[2]]$var$Mean)
  d <- megb_bench_data(); w <- tapply(d$pop$w, d$pop$dom, sum); g <- tapply(d$pop$reg, d$pop$dom, `[`, 1); o <- as.character(f[[1]]$ind$Domain)
  m <- lapply(f, function(x) tapply(x$ind_bench$Mean * w[o], g[o], sum) / tapply(w[o], g[o], sum))
  expect_equal(m[[1]], m[[2]])
})
