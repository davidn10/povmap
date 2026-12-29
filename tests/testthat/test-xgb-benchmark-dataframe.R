# xgb(benchmark = <data.frame>): the targets were ignored until 1.0.8.9063, and the weighted sample means were used instead.
testthat::skip_on_cran()

xdf <- function(bm, ...) {
  d <- megb_bench_data(); d$pop$ea <- seq_len(nrow(d$pop)); d$smp$ea <- seq_len(nrow(d$smp)); d$smp$sw <- 1 + (seq_len(nrow(d$smp)) %% 3)
  suppressWarnings(suppressMessages(xgb(p ~ x1 + x2, smp_data = d$smp, pop_data = d$pop, pop_weights = "w", smp_weights = "sw", domains = "dom",
    sub_domains = "ea", transformation = "no", mse = TRUE, B = 4, seed = 5, nrounds = 10, benchmark = bm, benchmark_level = "reg", ...)))
}
tg <- c(A = .4, B = .55, C = .7); tdf <- data.frame(reg = names(tg), Mean = unname(tg))

test_that("a data.frame of targets gives the results of the named vector and meets the targets", {
  d <- megb_bench_data(); w <- tapply(d$pop$w, d$pop$dom, sum); g <- tapply(d$pop$reg, d$pop$dom, `[`, 1)
  for (ty in c("auto", "ratio", "raking", "logit_raking")) {
    a <- xdf(tdf[3:1, ], benchmark_type = ty); b <- xdf(tg, benchmark_type = ty); o <- as.character(a$ind$Domain)
    expect_identical(a[c("ind", "var", "CI")], b[c("ind", "var", "CI")])
    m <- tapply(a$ind$Mean_bench * w[o], g[o], sum) / tapply(w[o], g[o], sum)
    expect_equal(as.numeric(m[names(tg)]), unname(tg), tolerance = 1e-8)
  }
  fac <- tdf; fac$reg <- factor(fac$reg); fac$Head_Count <- .1
  expect_identical(xdf(fac)$ind, xdf(tg)$ind)
  expect_identical(xdf(tdf, perturb_benchmark = TRUE)$var, xdf(tg, perturb_benchmark = TRUE)$var)
})

test_that("a data.frame gets the checks of a vector", {
  expect_error(xdf(tdf[1:2, ]), "no\\s+target"); expect_error(xdf(rbind(tdf, tdf[1, ])), "unique")
  expect_error(xdf(transform(tdf, Mean = c(.1, NA, .2))), "are NA"); expect_error(xdf(transform(tdf, Mean = "a")), "numeric column Mean")
})
