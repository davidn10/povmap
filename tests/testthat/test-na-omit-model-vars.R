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
  expect_match(paste(.w_msgs(.megb_fit(M))$warnings, collapse = " "), "megb: removed 3 of 384 population rows with a non-positive or missing weight")
})
test_that("xgb: NA outside the model drops nothing; NA in a model variable warns; a non-positive population weight warns", {
  skip_if_not_installed("xgboost"); M <- .na_data(); ref <- .w_msgs(.xgb_fit(M))
  M2 <- M; M2$smp$junk[c(3, 17)] <- NA; M2$pop$junk[c(5, 50)] <- NA; new <- .w_msgs(.xgb_fit(M2))
  expect_false(any(grepl("na.rm = TRUE removed", new$warnings))); expect_identical(new$value$ind, ref$value$ind)
  M3 <- M; M3$smp$x1[4] <- NA; M3$pop$x2[7] <- NA; w3 <- paste(.w_msgs(.xgb_fit(M3))$warnings, collapse = " | ")
  expect_match(w3, "xgb: na.rm = TRUE removed 1 of 108 sample rows"); expect_match(w3, "xgb: na.rm = TRUE removed 1 of 384 population rows")
  M4 <- M; M4$pop$w[c(1, 2)] <- 0; expect_match(paste(.w_msgs(.xgb_fit(M4))$warnings, collapse = " "), "xgb: removed 2 of 384 population rows with a non-positive or missing weight")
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

## ---- review fixes: megb_em outcome / weights, NA benchmark group, hdp and ell, NA weights ------------------------------------
test_that("megb_em called directly: a missing weight removes the row with a warning; a missing outcome is refused by the engine's input check (as before)", {
  skip_if_not_installed("xgboost"); M <- .na_data(); smp <- M$smp[, c("dom", "x1", "x2")]; pop <- M$pop[, c("dom", "x1", "x2")]
  run <- function(Y, w) suppressMessages(povmap:::megb_em(Y = Y, X = smp[, -1], dom_name = "dom", smp_data = smp, pop_data = pop, gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 20),
    seed = 5, smp_weights_vec = w, cv_folds = "domain", cv_nfold = 3, predict_sampled = "full", predict_unsampled = "full"))
  Y <- M$smp$y; Y[c(2, 9)] <- NA
  expect_error(run(Y, M$smp$wt), "missing values")             # input_checks_megb asserts a complete outcome, so the removal of a missing outcome is a second line of defence
  w2 <- M$smp$wt; w2[5] <- NA; r2 <- .w_msgs(run(M$smp$y, w2)); expect_match(paste(r2$warnings, collapse = " "), "megb_em: na.rm = TRUE removed 1 of 108 sample rows")
  expect_equal(nrow(r2$value$inp_smp_data$smp_data), 107)
  r0 <- .w_msgs(run(M$smp$y, M$smp$wt)); expect_false(any(grepl("removed", r0$warnings)))
})
test_that("an NA benchmark group in the population keeps those areas and leaves them unbenchmarked (factor 1); the other groups match a fit where the group is absent from the targets", {
  skip_if_not_installed("xgboost"); M <- .na_data(); bm <- c(R1 = 0.5, R2 = 0.2, R3 = 0.1); bad <- c("d05", "d23")      # d05 sampled, d23 unsampled
  fit <- function(P) suppressMessages(povmap::megb(fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt", pop_data = P, pop_weights = "w", domains = "dom", transformation = "no", mse = FALSE, na.rm = TRUE,
    seed = 3, cv_nfold = 3, gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 20), predict_sampled = "full", predict_unsampled = "full",
    benchmark = bm, benchmark_level = "reg", benchmark_type = "ratio"))
  PA <- M$pop; PA$reg[PA$dom %in% bad] <- NA; PB <- M$pop; PB$reg[PB$dom %in% bad] <- "ZZ"        # ZZ: a group with no target
  a <- .w_msgs(fit(PA)); b <- .w_msgs(fit(PB))
  expect_match(paste(a$warnings, collapse = " "), "megb: 32 population rows have a missing benchmark group and are not benchmarked")
  expect_false(any(grepl("benchmark group", b$warnings)))
  ia <- a$value$ind; ib <- b$value$ind; expect_identical(sort(as.character(ia$Domain)), sort(as.character(ib$Domain)))     # the NA-group areas are kept
  ia <- ia[order(ia$Domain), ]; ib <- ib[order(ib$Domain), ]
  expect_equal(ia$Mean_bench, ib$Mean_bench, tolerance = 1e-12)
  expect_equal(ia$Mean_bench[ia$Domain %in% bad], ia$Mean[ia$Domain %in% bad], tolerance = 1e-12)             # factor 1
  expect_gt(max(abs(ia$Mean_bench[!ia$Domain %in% bad] - ia$Mean[!ia$Domain %in% bad])), 1e-6)                 # the other groups are benchmarked
})
test_that("an NA benchmark group in the sample still drops the sample row (benchmark_level is a sample drop column)", {
  skip_if_not_installed("xgboost"); M <- .na_data(); M$smp$reg[3] <- NA
  r <- .w_msgs(suppressMessages(povmap::megb(fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt", pop_data = M$pop, pop_weights = "w", domains = "dom", transformation = "no", mse = FALSE, na.rm = TRUE,
    seed = 3, cv_nfold = 3, gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 20), predict_sampled = "full", predict_unsampled = "full",
    benchmark = c(R1 = 0.5, R2 = 0.2, R3 = 0.1), benchmark_level = "reg", benchmark_type = "ratio")))
  expect_match(paste(r$warnings, collapse = " "), "megb: na.rm = TRUE removed 1 of 108 sample rows")
})
.eu <- function() { data("eusilcA_pop", package = "povmap", envir = environment()); data("eusilcA_smp", package = "povmap", envir = environment())
  ds <- unique(as.character(eusilcA_smp$district))[1:6]; dp <- unique(c(ds, as.character(eusilcA_pop$district)[!duplicated(eusilcA_pop$district)][1:8]))
  list(smp = eusilcA_smp[as.character(eusilcA_smp$district) %in% ds, ], pop = eusilcA_pop[as.character(eusilcA_pop$district) %in% dp, ]) }
test_that("hdp framework (framework_hdp: smp_vars at R/framework_ebphdp.R:31, pop_vars at :33): NA outside the model drops nothing; NA in the model warns", {
  E <- .eu(); fx <- eqIncome ~ gender + eqsize + cash + self_empl
  fw <- function(s, p, na = TRUE) povmap:::framework_hdp(fixed = fx, pop_data = p, pop_domains = "district", smp_data = s, smp_domains = "district", threshold = function(y) 0.6 * stats::median(y), na.rm = na,
    aggregate_to = NULL, weights = NULL, pop_weights = NULL, custom_indicator = NULL, Q = c(0.1, 0.5, 0.9), method = "LBP", tol = 1e-6, maxit = 10, k_b = 1.345, k_sigma_u = 2.5, k_sigma_e = 2.5)
  s0 <- E$smp; p0 <- E$pop; s1 <- s0; p1 <- p0; s1$unrelated <- 1; p1$unrelated <- 1; s1$unrelated[2] <- NA; p1$unrelated[3] <- NA
  a <- .w_msgs(fw(s1, p1)); expect_false(any(grepl("removed", a$warnings))); expect_equal(a$value$N_smp, nrow(s0)); expect_equal(a$value$N_pop, nrow(p0))     # nothing dropped
  expect_no_error(fw(s1, p1, na = FALSE))                      # na.rm = FALSE stops only on NAs in the model columns, not on the unused one
  s2 <- s0; s2$cash[c(1, 2)] <- NA; expect_match(paste(.w_msgs(fw(s2, p0))$warnings, collapse = " "), "ebp .hdp.: na.rm = TRUE removed 2 of")
})
test_that("ell (framework_ell: smp_vars at R/framework_ell.R:21 and :24, pop_vars at :28): NA outside the model drops nothing; NA in the model warns", {
  E <- .eu(); fx <- eqIncome ~ gender + eqsize + cash + self_empl
  run <- function(s, p) suppressMessages(povmap::ell(fixed = fx, pop_data = p, pop_domains = "district", smp_data = s, smp_domains = "district", L = 2, na.rm = TRUE, transformation = "no"))
  s0 <- E$smp; p0 <- E$pop; s1 <- s0; p1 <- p0; s1$unrelated <- 1; p1$unrelated <- 1; s1$unrelated[2] <- NA; p1$unrelated[3] <- NA
  a <- .w_msgs(run(s1, p1)); expect_false(any(grepl("removed", a$warnings)))
  s2 <- s0; s2$cash[c(1, 2)] <- NA; expect_match(paste(.w_msgs(run(s2, p0))$warnings, collapse = " "), "ell: na.rm = TRUE removed 2 of")
})
test_that("NA population weights (na.rm = FALSE) are removed with the non-positive ones, not turned into NA rows", {
  skip_if_not_installed("xgboost"); M <- .na_data(); M$pop$w[c(1, 2)] <- 0; M$pop$w[3] <- NA
  r <- .w_msgs(suppressMessages(povmap::megb(fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt", pop_data = M$pop, pop_weights = "w", domains = "dom", transformation = "no", mse = FALSE, na.rm = FALSE,
    seed = 3, cv_nfold = 3, gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 20), predict_sampled = "full", predict_unsampled = "full")))
  expect_match(paste(r$warnings, collapse = " "), "megb: removed 3 of 384 population rows with a non-positive or missing weight"); expect_false(anyNA(r$value$ind$Mean))
})
test_that("xgb: an all-missing benchmark group in the population keeps the rows and warns, then xgb's own guard stops because that group has no benchmark target (as it does for any group without a target)", {
  skip_if_not_installed("xgboost"); M <- .na_data(); M$pop$reg[M$pop$dom %in% c("d05", "d23")] <- NA
  w <- character(); err <- tryCatch(withCallingHandlers(.xgb_fit(M, benchmark = c(R1 = 0.5, R2 = 0.2, R3 = 0.1), benchmark_level = "reg", benchmark_type = "ratio"),
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }), error = function(e) conditionMessage(e))
  expect_match(paste(w, collapse = " "), "xgb: 32 population rows have a missing benchmark group and are not benchmarked"); expect_match(err, "no target for the reg group")
})

## ---- mixed benchmark groups in a domain ---------------------------------------------------------------------------------
.bm_fit <- function(M, P, na = TRUE) suppressMessages(povmap::megb(fixed = y ~ x1 + x2, smp_data = M$smp, smp_weights = "wt", pop_data = P, pop_weights = "w", domains = "dom", transformation = "no", mse = FALSE, na.rm = na,
  seed = 3, cv_nfold = 3, gradient_params = list(eta = 0.3, max_depth = 2, subsample = 1, nrounds = 20), predict_sampled = "full", predict_unsampled = "full",
  benchmark = c(R1 = 0.5, R2 = 0.2, R3 = 0.1), benchmark_level = "reg", benchmark_type = "ratio"))
test_that("benchmark group, case 1: some rows missing in a domain whose other rows share one group: with na.rm = TRUE the rows get that group (warning with the count), nothing is removed", {
  skip_if_not_installed("xgboost"); M <- .na_data(); ref <- .w_msgs(.bm_fit(M, M$pop))
  P <- M$pop; ix <- which(P$dom == "d02")[1:4]; ix2 <- which(P$dom == "d20")[1:3]; P$reg[c(ix, ix2)] <- NA            # d02 sampled, d20 unsampled; the other rows of each carry one group
  r <- .w_msgs(.bm_fit(M, P)); expect_match(paste(r$warnings, collapse = " "), "megb: 7 population rows with a missing benchmark group were assigned the group of their domain")
  expect_false(any(grepl("not benchmarked", r$warnings))); expect_identical(r$value$ind, ref$value$ind)             # same data after the fill: identical results, no row removed
  expect_error(.bm_fit(M, P, na = FALSE), "set na.rm = TRUE to assign the group")        # na.rm = FALSE: no fill, and a domain with missing and non-missing groups is refused with a clear message
})
test_that("benchmark group, case 2: a domain with two or more distinct groups stops with a clear error, whatever na.rm", {
  skip_if_not_installed("xgboost"); M <- .na_data(); P <- M$pop; ix <- which(P$dom == "d03")[1:3]; P$reg[ix] <- "R3"; P$reg[which(P$dom == "d03")[4]] <- NA
  expect_error(.bm_fit(M, P, na = TRUE), "megb: 1 domain.s. have more than one benchmark group in the population data .d03.")
  expect_error(.bm_fit(M, P, na = FALSE), "more than one benchmark group")
})
test_that("benchmark group, case 3: a domain whose rows are all missing stays unbenchmarked (factor 1) and is counted", {
  skip_if_not_installed("xgboost"); M <- .na_data(); P <- M$pop; P$reg[P$dom == "d23"] <- NA
  r <- .w_msgs(.bm_fit(M, P)); expect_match(paste(r$warnings, collapse = " "), "megb: 16 population rows have a missing benchmark group and are not benchmarked"); expect_false(any(grepl("assigned the group", r$warnings)))
  i <- r$value$ind; expect_equal(i$Mean_bench[i$Domain == "d23"], i$Mean[i$Domain == "d23"], tolerance = 1e-12)
})
