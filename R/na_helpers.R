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
  n <- sum(is.na(w) | w <= 0)                # non-positive or missing: the filters keep which(w > 0), so an NA weight does not create an NA row
  if (n > 0)
    warning(sprintf("%s: removed %d of %d %s rows with a non-positive or missing weight.", fn, n, length(w), what), call. = FALSE)
  invisible(n)
}

# Missing benchmark group in the population frame.
#  - A domain with two or more distinct non-missing groups stops with an error, whatever na.rm is: the benchmark group must be constant within a domain.
#  - fill = TRUE (na.rm = TRUE): a row with a missing group in a domain whose other rows all share one group gets that group (counted in a warning); rows are never removed.
#  - A domain in which every row has a missing group is KEPT and left unbenchmarked (factor 1); those rows are counted in a warning. With fill = FALSE (na.rm = FALSE) no row is changed.
.na_pop_benchmark_group <- function(pop_data, domains, benchmark_level, fn, fill = FALSE) {
  if (is.null(benchmark_level) || !benchmark_level %in% colnames(pop_data)) return(pop_data)
  g    <- pop_data[[benchmark_level]]
  miss <- is.na(g)
  dom  <- as.character(pop_data[[domains]])
  ng   <- tapply(as.character(g[!miss]), dom[!miss], function(z) length(unique(z)))
  bad  <- names(ng)[ng > 1L]
  if (length(bad))
    stop(sprintf("%s: %d domain(s) have more than one benchmark group in the population data (%s%s); the benchmark group must be constant within a domain.",
                 fn, length(bad), paste(utils::head(bad, 3), collapse = ", "), if (length(bad) > 3) ", ..." else ""), call. = FALSE)
  if (!any(miss)) return(pop_data)
  if (!fill) {                                                                      # na.rm = FALSE: nothing is changed, so a domain with both missing and non-missing groups cannot be benchmarked
    mixed <- unique(dom[miss][dom[miss] %in% dom[!miss]])
    if (length(mixed))
      stop(sprintf("%s: %d domain(s) have population rows with a missing benchmark group and rows with a group (%s%s); set na.rm = TRUE to assign the group of the domain.",
                   fn, length(mixed), paste(utils::head(mixed, 3), collapse = ", "), if (length(mixed) > 3) ", ..." else ""), call. = FALSE)
  }
  if (fill) {
    dn   <- unique(dom[!miss])                                                       # domains that have rows with a group: all those rows share one group
    one  <- g[!miss][match(dn, dom[!miss])]                                          # that group, in the column's own type
    fill_ix <- which(miss & dom %in% dn)
    if (length(fill_ix)) {
      pop_data[[benchmark_level]][fill_ix] <- one[match(dom[fill_ix], dn)]
      warning(sprintf("%s: %d population rows with a missing benchmark group were assigned the group of their domain.", fn, length(fill_ix)), call. = FALSE)
      miss <- is.na(pop_data[[benchmark_level]])
    }
  }
  if (any(miss))
    warning(sprintf("%s: %d population rows have a missing benchmark group and are not benchmarked.", fn, sum(miss)), call. = FALSE)
  pop_data
}
