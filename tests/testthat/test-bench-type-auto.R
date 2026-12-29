res <- function(type = "auto", y = c(0, .2, 1), bm = data.frame(g = 1:2, Mean = c(.1, .4)), lev = "g", tr = "no")
  suppressMessages(povmap:::.resolve_benchmark_type(type, y, bm, lev, tr, "megb"))

test_that("the default benchmark type follows the range of the outcome and the targets", {
  expect_identical(res(), "logit_raking")
  expect_identical(res(bm = "Mean"), "logit_raking")
  expect_identical(res(y = data.frame(y = c(0, NA, 1))), "logit_raking")
  expect_identical(res(y = c(0, 1.2)), "ratio")
  expect_identical(res(y = c(-.1, .5)), "ratio")
  expect_identical(res(bm = data.frame(g = 1, Mean = 1.1)), "ratio")
  expect_identical(res(lev = NULL), "ratio")
  expect_identical(res(tr = "log"), "ratio")
  expect_identical(res(tr = "arcsin"), "logit_raking")
})

test_that("a named type is kept, and only a benchmark gives a message", {
  for (ty in c("ratio", "raking", "logit_raking")) expect_silent(expect_identical(
    povmap:::.resolve_benchmark_type(ty, c(0, 1), "Mean", "g", "no", "xgb"), ty))
  expect_silent(povmap:::.resolve_benchmark_type("auto", c(0, 1), NULL, NULL, "no", "xgb"))
  expect_message(povmap:::.resolve_benchmark_type("auto", c(0, 1), "Mean", "g", "no", "xgb"), "xgb\\(\\): benchmark_type = \"logit_raking\"")
})

test_that("megb() by default gives the logit raking results for a rate and returns the type", {
  cfg <- list(f = p ~ x1 + x2, tr = "no", bt = "logit_raking"); a <- megb_bench_run(cfg)
  cfg$bt <- "auto"; b <- megb_bench_run(cfg)
  expect_identical(b$benchmark_type, "logit_raking")
  expect_identical(a[c("ind", "var", "ind_bench", "var_bench", "CI_bench")], b[c("ind", "var", "ind_bench", "var_bench", "CI_bench")])
})
