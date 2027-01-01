# xgb(tune = TRUE, tune_rule = "reference") and the parts it is built from: even folds, areas weighted by sample size, a
# reference configuration in the search, and the reference rule of xgb_top_configs().

src <- readLines(test_path("test_xgb_oof_pools.R"))
eval(parse(text = src[seq_len(grep("^cfg_b <-", src))]))
hp <- povmap:::.xgb_hp_names
REF <- list(nround = 15, max_depth = 2, colsample_bytree = 0.8, colsample_bylevel = 1, colsample_bynode = 1, subsample = 0.8,
            min_child_weight = 5, eta = 0.1, gamma = 0, max_delta_step = 0, lambda = 1, alpha = 0)
BND <- list(eta = c(0.02, 0.3), max_depth = c(1, 4), nround = c(5, 30))
d <- make_pool_data()
## areas of unequal size
d$smp <- d$smp[-which(d$smp$dom %in% unique(d$smp$dom)[1:3])[c(TRUE, FALSE)], ]
tune_it <- function(...) {
  a <- utils::modifyList(list(y ~ x1 + x2, d$smp, "wt", domains = "dom", transformation = "arcsin", seed = 4, nthread = 1, folds = 4,
                              search = "random", n_iter = 12, bounds = BND), list(...))
  suppressWarnings(suppressMessages(do.call(xgb_tune, a)))
}
xgb_it <- function(...) {
  a <- utils::modifyList(list(fixed = y ~ x1 + x2, smp_data = d$smp, smp_weights = "wt", pop_data = d$pop, pop_weights = "npop",
                              domains = "dom", sub_domains = "sub", transformation = "arcsin", bootstrap = FALSE, L = 10, seed = 11), list(...))
  utils::capture.output(r <- suppressWarnings(suppressMessages(do.call(povmap::xgb, a)))); r
}

test_that("a default search has the results and elements of a search without the new arguments", {
  skip_if_not_installed("xgboost")
  a <- tune_it(); b <- tune_it(even_folds = FALSE, area_weights = "equal", reference = NULL)
  expect_identical(a, b)
  expect_false(any(c("area_errors", "reference_row", "area_weights") %in% names(a)))
})

test_that("even_folds balances the folds", {
  skip_if_not_installed("xgboost")
  n <- table(tune_it(even_folds = TRUE, n_iter = 1)$fold_assignment$fold)
  expect_length(n, 4); expect_lte(diff(range(n)), 1)
  expect_error(tune_it(even_folds = NA), "even_folds must be")
})

test_that("the reference is the last candidate, survives the cuts and leaves the other scores alone", {
  skip_if_not_installed("xgboost")
  a <- tune_it(); b <- tune_it(reference = REF)
  expect_equal(b$reference_row, 13L)
  expect_equal(unlist(b$candidates[13, hp]), unlist(REF))
  expect_equal(b$cv_by_fold[1:12, ], a$cv_by_fold)
  ## the equal-weight fold scores follow from the errors by area
  e <- b$area_errors
  expect_equal(unname(t(rowsum(e$sq_error, e$areas$fold) / as.numeric(table(e$areas$fold)))), b$cv_by_fold)
  bad <- utils::modifyList(REF, list(nround = 1, eta = 0.001))    # the worst candidate by far
  cut <- tune_it(reference = bad, cuts = c("1" = 0.5, "2" = 0.25))
  expect_equal(which(is.finite(cut$candidates$mse))[-4], sort(order(rowMeans(cut$cv_by_fold[1:12, 1:2]))[1:3]))
  expect_true(is.finite(cut$candidates$mse[13]))
  expect_equal(max(cut$candidates$mse, na.rm = TRUE), cut$candidates$mse[13])
  expect_error(tune_it(reference = REF[-1]), "missing: nround")
  expect_error(tune_it(reference = c(REF, zzz = 1)), "not recognised: zzz")
})

test_that("area_weights = \"sample_size\" is the mean squared area error over sample rows", {
  skip_if_not_installed("xgboost")
  a <- tune_it(area_weights = "sample_size"); e <- a$area_errors
  n <- table(d$smp$dom)
  expect_equal(e$areas$n, as.numeric(n[e$areas$domain])); expect_gt(length(unique(e$areas$n)), 1)
  expect_equal(a$candidates$mse, colSums(e$sq_error * e$areas$n) / sum(e$areas$n))
  expect_equal(a$mse_oos, min(a$candidates$mse))
  b <- tune_it(reference = REF)$area_errors                       # same folds and fits, equal weights
  expect_equal(e$sq_error, b$sq_error[, 1:12])
  expect_error(tune_it(area_weights = "sample_size", score_scale = "training"), "no areas to weight")
})

fake <- function(E, n = NULL, ref = ncol(E)) {
  k <- ncol(E); cand <- as.data.frame(lapply(REF, rep, k)); cand$nround <- 10 * seq_len(k)
  c(list(candidates = cand, cv_by_fold = E, reference_row = ref,
         area_errors = list(areas = data.frame(domain = seq_len(nrow(E)), fold = 1, n = if (is.null(n)) 1 else n), sq_error = E)),
    if (!is.null(n)) list(area_weights = "sample_size"))
}
pick <- function(...) xgb_top_configs(fake(...), rule = "reference")

test_that("the reference stays unless it is beaten by more than one paired standard error", {
  base <- c(1, 2, 3, 4)
  se1 <- c(-1, 1, -1, 1); se1 <- se1 / (stats::sd(se1) / 2)      # mean 0 and standard error 1 over the 4 areas
  s <- pick(cbind(base + 0.1 * se1 - 0.09, base))
  expect_equal(s$nrounds, 20); expect_true(attr(s, "reference")$kept); expect_equal(s$weight, 1)
  expect_equal(attr(s, "reference")$difference, -0.09); expect_equal(attr(s, "reference")$se, 0.1)
  s <- pick(cbind(base + 0.1 * se1 - 0.11, base))
  expect_equal(s$nrounds, 10); expect_false(attr(s, "reference")$kept)
  expect_true(attr(pick(cbind(base + 1, base)), "reference")$kept)           # the reference has the lowest score
  expect_true(attr(pick(cbind(base, base)), "reference")$kept)               # a tie
})

test_that("the average holds the tuned configurations near the best, without the reference, at most cap", {
  base <- c(5, 6, 7, 8); z <- c(-1, 1, -1, 1)
  E <- cbind(base + 1 * z + 0.2, base, base + 0.1 * z + 0.5, base + 3)        # near the best, best, not near, reference
  s <- pick(E)
  expect_equal(s$nrounds, c(20, 10)); expect_equal(s$weight, c(.5, .5)); expect_equal(attr(s, "rows"), c(2, 1))
  many <- cbind(base, sapply(1:11, function(i) base + i / 100 + z), base + 3)
  expect_equal(nrow(pick(many)), 8); expect_equal(nrow(xgb_top_configs(fake(many), rule = "reference", cap = 3)), 3)
  cut <- E; cut[3:4, 2] <- NA                                                # dropped early: takes no part
  expect_equal(attr(pick(cut), "reference")$best_row, 1)
})

test_that("areas count by sample size in the test when the search weighted them", {
  E <- cbind(c(1, 2, 3, 9), c(2, 3, 4, 4))                                    # better in three areas, much worse in the last
  expect_true(attr(pick(E), "reference")$kept)
  s <- pick(E, n = c(100, 101, 99, 1)); r <- attr(s, "reference")
  n <- c(100, 101, 99, 1); dd <- (E[, 1] - E[, 2]) * n / mean(n)
  expect_false(r$kept); expect_equal(r$difference, mean(dd)); expect_equal(r$se, stats::sd(dd) / 2)
})

test_that("rule = \"reference\" says what it needs", {
  skip_if_not_installed("xgboost")
  expect_error(xgb_top_configs(tune_it(), rule = "reference"), "run with reference")
  f <- fake(cbind(1:4, 2:5)); expect_error(xgb_top_configs(list(f, f), rule = "reference"), "takes one")
})

test_that("xgb(tune_rule = \"reference\") equals the call with the chosen configurations", {
  skip_if_not_installed("xgboost")
  skip_on_cran()
  args <- list(folds = 4, n_iter = 12, bounds = BND, reference = REF)
  drop <- function(e) { e[c("out_call", "model", "models", "tune")] <- NULL; e }
  weak <- utils::modifyList(args, list(reference = utils::modifyList(REF, list(nround = 1, eta = 0.001))))
  for (a in list(args, weak)) {
    e <- xgb_it(tune = TRUE, tune_rule = "reference", tune_args = a)
    tn <- tune_it(seed = 11, cuts = povmap:::.XGB_TUNE_CUTS, even_folds = TRUE, area_weights = "sample_size", reference = a$reference)
    expect_equal(e$tune$candidates, tn$candidates)
    s <- xgb_top_configs(tn, rule = "reference")
    expect_equal(e$tune$selection, attr(s, "reference"))
    expect_equal(e$configs$nrounds, s$nrounds)
    expect_identical(drop(e), drop(xgb_it(configs = s)))
  }
  expect_false(e$tune$selection$kept)                          # the weak reference does not stay
  ## a reference that stays gives the plain call with its values
  strong <- xgb_it(tune = TRUE, tune_rule = "reference", tune_args = utils::modifyList(args, list(n_iter = 2, bounds = list(nround = c(1, 2)), eta = 0.01, search = "random")))
  expect_true(strong$tune$selection$kept)
  one <- do.call(xgb_it, stats::setNames(REF, sub("^nround$", "nrounds", names(REF))))
  expect_identical(strong$ind, one$ind)
})

test_that("the default reference is the default set, and tune_rule is refused where it does not apply", {
  skip_if_not_installed("xgboost")
  sr <- povmap:::.xgb_tune_search(list(), "reference")
  expect_equal(sr$reference, "default"); expect_true(sr$even_folds); expect_equal(sr$area_weights, "sample_size")
  expect_equal(unname(unlist(povmap:::.xgb_check_reference("default"))), unname(unlist(povmap:::.XGB_DEFAULT_SET[sub("^nround$", "nrounds", hp)])))
  expect_identical(povmap:::.xgb_tune_search(list()), povmap:::.xgb_tune_search(list(), "best"))
  expect_error(xgb_it(tune = TRUE, tune_rule = "reference", bootstrap = TRUE), "point estimates only")
  expect_error(xgb_it(tune_rule = "reference"), "only with tune = TRUE")
  expect_error(xgb_it(tune = TRUE, tune_rule = "reference", tune_args = list(keep_candidates = FALSE)), "needs a reference")
  expect_equal(formals(povmap::xgb)$tune, FALSE); expect_equal(eval(formals(povmap::xgb)$tune_rule)[1], "best")
})
