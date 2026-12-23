# Report helpers: ebp_reportdescriptives(), ebp_test_means(), ebp_reportcoef_table() and
# ebp_report_byrank(). Expected values are computed here from the model and the data directly.
testthat::skip_on_cran()

data("eusilcA_pop", envir = environment())
data("eusilcA_smp", envir = environment())
f <- eqIncome ~ gender + eqsize + cash + self_empl + unempl_ben + age_ben + surv_ben + sick_ben +
  dis_ben + rent + fam_allow + house_allow + cap_inv + tax_adj

set.seed(1)
m <- suppressMessages(ebp(fixed = f, pop_data = eusilcA_pop, pop_domains = "district",
                          smp_data = eusilcA_smp, smp_domains = "district", na.rm = TRUE,
                          weights = "weight", pop_weights = "hhsize", MSE = TRUE,
                          weights_type = "nlme", B = 5, L = 5))

test_that("ebp_reportdescriptives: CVs by CV_level are weighted means of the domain CVs", {
  set.seed(1)
  dr <- suppressMessages(direct(y = "eqIncome", smp_data = eusilcA_smp, smp_domains = "district",
                                weights = "weight", var = TRUE, B = 5))
  d <- suppressMessages(ebp_reportdescriptives(model = m, direct = dr, smp_data = eusilcA_smp,
                                               weights = "weight", pop_weights = "hhsize",
                                               CV_level = "state", pop_data = eusilcA_pop,
                                               pop_domains = "district"))
  st <- unique(eusilcA_pop[, c("district", "state")])
  st <- stats::setNames(as.character(st$state), as.character(st$district))
  dom <- intersect(as.character(m$ind$Domain), unique(as.character(eusilcA_smp$district)))
  area <- st[dom]

  ebp_cv <- sqrt(m$MSE$Head_Count[match(dom, m$MSE$Domain)]) /
    m$ind$Head_Count[match(dom, m$ind$Domain)]
  pw <- tapply(eusilcA_pop$hhsize, as.character(eusilcA_pop$district), sum)[dom]
  sw <- tapply(eusilcA_smp$weight, as.character(eusilcA_smp$district), sum)[dom]
  dir_cv <- (sqrt(dr$MSE$Head_Count) / dr$ind$Head_Count)[match(dom, dr$ind$Domain)]
  exp_ebp <- sapply(split(seq_along(dom), area), function(i) sum(ebp_cv[i] * pw[i] / sum(pw[i]), na.rm = TRUE))
  exp_dir <- sapply(split(seq_along(dom), area), function(i) sum(dir_cv[i] * sw[i] / sum(sw[i]), na.rm = TRUE))

  lab <- sub("CV for Area: ", "", d$cv_table$indicator)
  expect_setequal(lab, names(exp_ebp))
  expect_equal(d$cv_table$ebp_cv, unname(exp_ebp[lab]))
  expect_equal(d$cv_table$direct_cv, unname(exp_dir[lab]))
})

test_that("ebp_reportdescriptives: the survey poverty rate uses the weights of the same households", {
  set.seed(1)
  dr <- suppressMessages(direct(y = "eqIncome", smp_data = eusilcA_smp, smp_domains = "district",
                                weights = "weight", var = TRUE, B = 5))
  d <- suppressMessages(ebp_reportdescriptives(model = m, direct = dr, smp_data = eusilcA_smp,
                                               weights = "weight", pop_weights = "hhsize",
                                               CV_level = "state", pop_data = eusilcA_pop,
                                               pop_domains = "district"))
  thr <- 0.6 * median(eusilcA_smp$eqIncome)
  # poverty_df is returned formatted, as character
  expect_equal(as.numeric(d$poverty_df$survey[1]),
               sum(eusilcA_smp$weight * (eusilcA_smp$eqIncome < thr)) / sum(eusilcA_smp$weight),
               tolerance = 1e-6)
})

test_that("ebp_test_means divides the difference by the standard errors of the means", {
  set.seed(1)
  census <- data.frame(x = rnorm(20000), z = rnorm(20000))
  survey <- data.frame(x = rnorm(2000, mean = 0.2), z = rnorm(2000), w = 10)
  r <- ebp_test_means(varlist = c("x", "z"), smp_data = survey, pop_data = census, weights = "w")
  expect_lt(r$pvalue[r$variable == "x"], 1e-6)
  se <- function(v, w) {
    mu <- sum(w * v) / sum(w)
    sqrt(length(v) / (length(v) - 1) * sum(w^2 * (v - mu)^2)) / sum(w)
  }
  zs <- (mean(census$z) - mean(survey$z)) / sqrt(se(survey$z, survey$w)^2 + se(census$z, rep(1, 20000))^2)
  expect_equal(r$pvalue[r$variable == "z"], 2 * stats::pnorm(-abs(zs)))
  r1 <- ebp_test_means(varlist = "x", smp_data = survey, pop_data = census, weights = "w")
  expect_equal(nrow(r1), 1)
})

test_that("ebp_reportcoef_table: stars, decimals for negative values, options restored", {
  op <- getOption("scipen")
  tab <- ebp_reportcoef_table(m, decimals = 4)
  expect_identical(getOption("scipen"), op)
  cf <- coef(summary(m$model))
  p <- cf[, "p-value"]
  stars <- ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
  expect_identical(sub("^[^*]*", "", tab$coeff), unname(stars))
  big <- abs(cf[, "Value"]) >= 0.0005
  expect_identical(sub("\\*+$", "", tab$coeff)[big],
                   unname(trimws(format(round(cf[big, "Value"], 4), nsmall = 4))))
})

test_that("ebp_report_byrank works with its default pop_weights = NULL", {
  r <- ebp_report_byrank(model = m, pop_data = eusilcA_pop, pop_domains = "district")
  n <- table(as.character(eusilcA_pop$district))
  expect_equal(r$population, as.numeric(n[r$domain]))
})
