# NA removal restricted to the columns an estimator uses (model variables, domain, weights, benchmark variables),
# and a warning that states how many rows were dropped.
#
# Before, framework_megb() and framework_xgb() called na.omit() on the WHOLE sample and population data frames, so an NA in
# a column that is not used by the model dropped the row silently. The same rows are now kept; rows that are dropped are
# counted in a warning, separately for the sample and the population.

# Rows of `data` that are complete in the columns `cols` (columns not present in `data` are ignored).
.na_complete_rows <- function(data, cols) {
  cols <- intersect(unique(as.character(cols)), colnames(data))
  if (!length(cols)) return(rep(TRUE, nrow(data)))
  stats::complete.cases(data[, cols, drop = FALSE])
}

# na.rm = TRUE: drop the rows with an NA in `cols`; warn with the count when rows are dropped.
# `what` is "sample" or "population"; `fn` the name of the estimator function for the message.
.na_drop <- function(data, cols, what, fn) {
  ok <- .na_complete_rows(data, cols)
  if (all(ok)) return(data)
  warning(sprintf(paste0("%s: na.rm = TRUE removed %d of %d %s rows with missing values in the model variables, the domain, ",
                         "the weights or the benchmark variables. Missing values in other columns are ignored."),
                  fn, sum(!ok), length(ok), what), call. = FALSE)
  data[ok, , drop = FALSE]
}

# Population rows with a non-positive weight are removed by the frameworks; warn with the count.
.warn_nonpositive_weight <- function(w, what, fn) {
  n <- sum(w <= 0, na.rm = TRUE)
  if (n > 0)
    warning(sprintf("%s: removed %d of %d %s rows with a non-positive weight.", fn, n, length(w), what), call. = FALSE)
  invisible(n)
}
