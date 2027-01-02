# ebp() benchmark types "ratio_complement" and "ratio_bound" (see ?ebp), national and by benchmark_level.
# Before the fix "ratio_complement" stopped with "object 'estim_complement' not found", national
# "ratio_bound" returned the plain ratio estimates (rates above 1), and "ratio_bound" with a
# benchmark_level returned NA for every domain.
testthat::skip_on_cran()

data("eusilcA_pop", envir = environment())
data("eusilcA_smp", envir = environment())
f <- eqIncome ~ gender + eqsize + cash + self_empl + unempl_ben + age_ben + surv_ben + sick_ben +
  dis_ben + rent + fam_allow + house_allow + cap_inv + tax_adj

fit_bench <- function(bt, bench, lev = NULL) {
  set.seed(1)
  suppressMessages(ebp(fixed = f, pop_data = eusilcA_pop, pop_domains = "district",
                       smp_data = eusilcA_smp, smp_domains = "district", L = 2, threshold = 11000,
                       transformation = "log", na.rm = TRUE, weights = "weight",
                       benchmark = bench, benchmark_type = bt, benchmark_level = lev))
}
pop_share <- function(domains) {
  n <- table(as.character(eusilcA_pop$district))
  as.numeric(n[as.character(domains)]) / sum(n)
}

test_that("ratio_complement runs and meets the national target", {
  m <- fit_bench("ratio_complement", c(Head_Count = 0.15))
  hc <- m$ind$Head_Count_bench
  expect_false(anyNA(hc))
  expect_equal(sum(pop_share(m$ind$Domain) * hc), 0.15, tolerance = 1e-8)
  expect_true(all(hc <= 1))
})

test_that("national ratio_bound keeps rates at or below 1 and meets the target", {
  m <- fit_bench("ratio_bound", c(Head_Count = 0.6))
  hc <- m$ind$Head_Count_bench
  expect_true(max(m$ind$Head_Count * 0.6 / sum(pop_share(m$ind$Domain) * m$ind$Head_Count)) > 1)
  expect_true(all(hc >= 0 & hc <= 1))
  expect_equal(sum(pop_share(m$ind$Domain) * hc), 0.6, tolerance = 1e-8)
})

test_that("ratio_bound equals ratio when the ratio estimates stay below 1", {
  a <- fit_bench("ratio", c(Head_Count = 0.15))
  b <- fit_bench("ratio_bound", c(Head_Count = 0.15))
  expect_true(max(a$ind$Head_Count_bench) <= 1)
  expect_equal(b$ind$Head_Count_bench, a$ind$Head_Count_bench)
})

test_that("ratio_bound with a benchmark_level returns estimates that meet each target", {
  lb <- data.frame(state = sort(unique(as.character(eusilcA_pop$state))), Head_Count = 0.15)
  m <- fit_bench("ratio_bound", lb, "state")
  hc <- m$ind$Head_Count_bench
  expect_false(anyNA(hc))
  st <- unique(eusilcA_pop[, c("district", "state")])
  st <- stats::setNames(as.character(st$state), as.character(st$district))[as.character(m$ind$Domain)]
  w <- pop_share(m$ind$Domain)
  for (s in unique(st)) {
    expect_equal(sum(w[st == s] * hc[st == s]) / sum(w[st == s]), 0.15, tolerance = 1e-8, info = s)
  }
})
