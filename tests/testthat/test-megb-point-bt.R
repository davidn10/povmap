test_that("empirical smearing with normal moments reproduces the normal back-transformation", {
  s2 <- 0.2; rv <- c(0, 0.05, 0.1); eta <- c(0.3, 0.8, 1.2)
  sm <- list(m_exp = exp(s2 / 2), m_cos = exp(-2 * s2), m_sin = 0)
  for (tr in c("log", "poisson", "arcsin")) {
    nbt <- povmap:::.megb_make_corrected_bt(s2, tr)
    ebt <- povmap:::.megb_point_bt(nbt, "empirical", tr, smear = sm)
    expect_identical(attr(ebt, "errors"), "empirical")
    expect_equal(ebt(eta, rv), nbt(eta, rv), tolerance = 1e-12)
  }
})

test_that("normal errors, untransformed fits, plain arcsin and missing moments keep the normal form", {
  nbt <- povmap:::.megb_make_corrected_bt(0.2, "log")
  expect_identical(attr(povmap:::.megb_point_bt(nbt, "normal", "log", smear = list(m_exp = 1, m_cos = 1, m_sin = 0)),
                        "errors"), "normal")
  expect_identical(attr(povmap:::.megb_point_bt(nbt, "empirical", "no", smear = NULL), "errors"), "normal")
  expect_message(b <- povmap:::.megb_point_bt(nbt, "empirical", "log", smear = NULL), "normal errors instead")
  expect_identical(attr(b, "errors"), "normal")
  abt <- povmap:::.megb_make_corrected_bt(0.2, "arcsin", arcsin_plain = TRUE)
  expect_identical(attr(povmap:::.megb_point_bt(abt, "empirical", "arcsin",
                                                smear = list(m_exp = 1, m_cos = 1, m_sin = 0),
                                                arcsin_plain = TRUE), "errors"), "normal")
})
