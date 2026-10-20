# NA removal is restricted to the columns an estimator uses, and rows that are dropped are counted in a warning.
# (Before: framework_megb() and framework_xgb() called na.omit() on the whole sample and population frames, so an NA in a column
# outside the model dropped the row silently.)

## ---- small data with an unused column --------------------------------------------------------
.na_data <- function(D = 24, n_pop = 16, n_smp = 6, seed = 5) {
  set.seed(seed)
  pop <- data.frame(dom = factor(sprintf("d%02d", rep(seq_len(D), each = n_pop))), x1 = rnorm(D * n_pop), x2 = runif(D * n_pop), w = rpois(D * n_pop, 20) + 1)
  pop$sub <- sprintf("%s_%02d", pop$dom, rep(seq_len(n_pop), D)); pop$reg <- sprintf("R%d", (as.integer(pop$dom) - 1) %/% 8 + 1)
  pop$y <- 0.5 * pop$x1 + rnorm(D, 0, 0.3)[as.integer(pop$dom)] + rnorm(nrow(pop)); pop$junk <- rnorm(nrow(pop))
  keep <- unique(as.character(pop$dom))[1:18]
  smp <- do.call(rbind, lapply(split(pop[pop$dom %in% keep, ], droplevels(pop$dom[pop$dom %in% keep])), function(d) d[sample(nrow(d), n_smp), ]))
  smp$wt <- runif(nrow(smp), 0.5, 2); smp$dom <- as.character(smp$dom); pop$dom <- as.character(pop$dom); rownames(smp) <- NULL
  list(pop = pop, smp = smp)
}
.megb_fit <- function(M, ...) suppressMessages(povmap::megb(fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt", pop_data = M$pop, pop_weights = "w", domains = "dom", transformation = "no",
  mse = FALSE, na.rm = TRUE, seed = 3, cv_nfold = 3, gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 20), predict_sampled = "full", predict_unsampled = "full", ...))
.xgb_fit <- function(M, ...) suppressMessages(povmap::xgb(fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt", pop_data = M$pop, pop_weights = "w", domains = "dom", sub_domains = "sub",
  transformation = "no", area_pool = "in_sample", weightedBS = FALSE, bootstrap = FALSE, B = 2, L = 2, cpus = 1, seed = 3, nrounds = 10, eta = 0.3, max_depth = 2, colsample_bylevel = 1, colsample_bynode = 1,
  subsample = 1, na.rm = TRUE, ...))
.w_msgs <- function(expr) { w <- character(); r <- withCallingHandlers(expr, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }); list(value = r, warnings = w) }

test_that("megb: an NA in a column outside the model drops nothing and gives no warning", {
  skip_if_not_installed("xgboost"); M <- .na_data(); ref <- .w_msgs(.megb_fit(M))
  M2 <- M; M2$smp$junk[c(3, 17)] <- NA; M2$pop$junk[c(5, 50, 99)] <- NA
  new <- .w_msgs(.megb_fit(M2))
  expect_false(any(grepl("na.rm = TRUE removed", new$warnings)))
  expect_identical(new$value$ind, ref$value$ind)                      # same sample, same population: bit for bit
})
test_that("megb: an NA in a model variable drops the row and warns with the counts, sample and population separately", {
  skip_if_not_installed("xgboost"); M <- .na_data(); M$smp$x1[c(4, 9)] <- NA; M$pop$x2[7] <- NA
  r <- .w_msgs(.megb_fit(M)); w <- paste(r$warnings, collapse = " | ")
  expect_match(w, "megb: na.rm = TRUE removed 2 of 108 sample rows"); expect_match(w, "megb: na.rm = TRUE removed 1 of 384 population rows")
})
test_that("megb: an NA in the weights or the domain counts as a model column; a non-positive population weight warns", {
  skip_if_not_installed("xgboost"); M <- .na_data(); M$smp$wt[2] <- NA
  expect_match(paste(.w_msgs(.megb_fit(M))$warnings, collapse = " "), "removed 1 of 108 sample rows")
  M <- .na_data(); M$pop$w[c(1, 2, 3)] <- 0
  expect_match(paste(.w_msgs(.megb_fit(M))$warnings, collapse = " "), "megb: removed 3 of 384 population rows with a non-positive weight")
})
test_that("xgb: NA outside the model drops nothing; NA in a model variable warns; a non-positive population weight warns", {
  skip_if_not_installed("xgboost"); M <- .na_data(); ref <- .w_msgs(.xgb_fit(M))
  M2 <- M; M2$smp$junk[c(3, 17)] <- NA; M2$pop$junk[c(5, 50)] <- NA; new <- .w_msgs(.xgb_fit(M2))
  expect_false(any(grepl("na.rm = TRUE removed", new$warnings))); expect_identical(new$value$ind, ref$value$ind)
  M3 <- M; M3$smp$x1[4] <- NA; M3$pop$x2[7] <- NA; w3 <- paste(.w_msgs(.xgb_fit(M3))$warnings, collapse = " | ")
  expect_match(w3, "xgb: na.rm = TRUE removed 1 of 108 sample rows"); expect_match(w3, "xgb: na.rm = TRUE removed 1 of 384 population rows")
  M4 <- M; M4$pop$w[c(1, 2)] <- 0; expect_match(paste(.w_msgs(.xgb_fit(M4))$warnings, collapse = " "), "xgb: removed 2 of 384 population rows with a non-positive weight")
})
test_that("ebp: NA outside the model drops nothing and stops nothing (na.rm FALSE too); NA in the model warns", {
  data("eusilcA_pop", package = "povmap"); data("eusilcA_smp", package = "povmap")
  fx <- eqIncome ~ gender + eqsize + cash + self_empl; keep <- c("eqIncome", "gender", "eqsize", "cash", "self_empl", "district")
  ds <- unique(as.character(eusilcA_smp$district))[1:6]; dp <- unique(c(ds, as.character(eusilcA_pop$district)[!duplicated(eusilcA_pop$district)][1:8])); smp <- eusilcA_smp[as.character(eusilcA_smp$district) %in% ds, ]; pop <- eusilcA_pop[as.character(eusilcA_pop$district) %in% dp, ]
  smp$junk <- 1; pop$junk <- 1; smp$junk[2] <- NA; pop$junk[3] <- NA
  run <- function(s, p, na) suppressMessages(povmap::ebp(fixed = fx, pop_data = p, pop_domains = "district", smp_data = s, smp_domains = "district", L = 2, MSE = FALSE, na.rm = na, cpus = 1, seed = 4))
  expect_s3_class(run(smp, pop, FALSE), "ebp")                        # na.rm = FALSE: the NA in `junk` is not in the model, so no stop
  r <- .w_msgs(run(smp, pop, TRUE)); expect_false(any(grepl("removed", r$warnings))); expect_identical(r$value$ind, run(smp, pop, FALSE)$ind)
  smp2 <- smp; smp2$cash[c(1, 2)] <- NA; expect_match(paste(.w_msgs(run(smp2, pop, TRUE))$warnings, collapse = " "), "ebp: na.rm = TRUE removed 2 of")
})

## ---- bit-identical to povmap 1.0.7 on frames without NAs -----------------------------------------------
test_that("results are bit-identical to povmap 1.0.7 (tag xgb-convention-v0.6.5) on frames with no NA: megb, xgb, ebp", {
  skip_if_not_installed("xgboost"); lib <- Sys.getenv("POVMAP_LIB_107", "D:/David/R/lib-povmap-9888899"); skip_if_not(dir.exists(file.path(lib, "povmap")), "povmap 1.0.7 library not available")
  M <- .na_data(); tf <- tempfile(fileext = ".rds"); saveRDS(M, tf)
  mk <- function(libdir) { sf <- tempfile(fileext = ".R"); writeLines(c(sprintf(".libPaths(c('%s', .libPaths())); a <- commandArgs(TRUE); suppressMessages(library(povmap)); M <- readRDS(a[1])", libdir),
    "m <- suppressMessages(megb(fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = 'wt', pop_data = M$pop, pop_weights = 'w', domains = 'dom', transformation = 'no', mse = FALSE, na.rm = TRUE, seed = 3, cv_nfold = 3, gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 20), predict_sampled = 'full', predict_unsampled = 'full'))",
    "x <- suppressMessages(xgb(fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = 'wt', pop_data = M$pop, pop_weights = 'w', domains = 'dom', sub_domains = 'sub', transformation = 'no', area_pool = 'in_sample', weightedBS = FALSE, bootstrap = FALSE, B = 2, L = 2, cpus = 1, seed = 3, nrounds = 10, eta = 0.3, max_depth = 2, colsample_bylevel = 1, colsample_bynode = 1, subsample = 1, na.rm = TRUE))",
    "data('eusilcA_pop', package = 'povmap'); data('eusilcA_smp', package = 'povmap'); ds <- unique(as.character(eusilcA_smp$district))[1:6]; dp <- unique(c(ds, as.character(eusilcA_pop$district)[!duplicated(eusilcA_pop$district)][1:8])); sm <- eusilcA_smp[as.character(eusilcA_smp$district) %in% ds, ]; pp <- eusilcA_pop[as.character(eusilcA_pop$district) %in% dp, ]",
    "e <- suppressMessages(ebp(fixed = eqIncome ~ gender + eqsize + cash + self_empl, pop_data = pp, pop_domains = 'district', smp_data = sm, smp_domains = 'district', L = 2, MSE = FALSE, na.rm = TRUE, cpus = 1, seed = 4))",
    "saveRDS(list(megb = m$ind, xgb = x$ind, ebp = e$ind, v = as.character(packageVersion('povmap'))), a[2])"), sf); sf }
  rs <- file.path(R.home("bin"), "Rscript"); o_old <- tempfile(fileext = ".rds"); o_new <- tempfile(fileext = ".rds")
  system2(rs, c(mk(lib), tf, o_old), stdout = FALSE, stderr = FALSE); system2(rs, c(mk(dirname(find.package("povmap"))), tf, o_new), stdout = FALSE, stderr = FALSE)
  skip_if_not(file.exists(o_old) && file.exists(o_new), "could not run the reference"); old <- readRDS(o_old); new <- readRDS(o_new); expect_equal(old$v, "1.0.7")
  expect_identical(new$megb, old$megb); expect_identical(new$xgb, old$xgb); expect_identical(new$ebp, old$ebp)
})
