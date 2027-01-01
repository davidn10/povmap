# Free look, without fits: do the shares of rows and covariates go with lower tuning error in the saved full searches of December 28?
# searches: the saved wide50_cut searches, a list named "<setting>|<sample>", each with candidates (50 rows) and cv_by_fold.
# Only the first fold is used, because all 50 settings reached it. Later folds hold only the better settings, which would bias the comparison.
# One regression per setting, of the log of the error on the log or level of every searched value, with an intercept for each sample. Changes are in percent of RMSE for a share of 1 against 0.75.
# Standard errors are over samples: the slopes are also estimated leaving out one sample at a time (jackknife).
saved_search_look <- function(searches) {
  D <- do.call(rbind, lapply(names(searches), function(k) { z <- searches[[k]]; y <- as.matrix(z$cv_by_fold)[, 1]; stopifnot(nrow(z$candidates) == 50, all(is.finite(y)))
    data.frame(setting = sub("\\|[^|]*$", "", k), sample = k, y = .5 * log(y), z$candidates) }))
  rhs <- c("subsample", "colsample_bytree", "log(eta)", "log(nround)", "max_depth", "log(min_child_weight)", "log(pmax(lambda, 1e-4))", "log(eta * nround)^2", "I(log(eta * nround)^2)"); rhs <- rhs[-8]
  one <- function(d) { X <- stats::model.matrix(stats::reformulate(rhs), d)[, -1]; for (j in seq_len(ncol(X))) X[, j] <- X[, j] - stats::ave(X[, j], d$sample); y <- d$y - stats::ave(d$y, d$sample); 100 * .25 * stats::lm.fit(X, y)$coefficients[1:2] }
  R <- do.call(rbind, lapply(split(D, D$setting), function(d) { b <- one(d); u <- unique(d$sample); n <- length(u); J <- sapply(u, function(s) one(d[d$sample != s, ])); se <- sqrt((n - 1) / n * rowSums((J - rowMeans(J))^2))
    data.frame(setting = d$setting[1], samples = n, all_rows = b[1], se_rows = se[1], all_columns = b[2], se_columns = se[2]) }))
  k <- nrow(R); R <- rbind(R, data.frame(setting = "AVERAGE", samples = min(R$samples), all_rows = mean(R$all_rows), se_rows = sqrt(sum(R$se_rows^2)) / k, all_columns = mean(R$all_columns), se_columns = sqrt(sum(R$se_columns^2)) / k)); rownames(R) <- NULL
  R[-(1:2)] <- round(R[-(1:2)], 2); R
}
