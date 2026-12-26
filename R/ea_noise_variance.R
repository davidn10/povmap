#' Pooled sampling-noise variance of EA-level direct values
#'
#' Computes, from household-level survey data, the variance \eqn{s_j^2} that \code{\link{xgb}} (with
#' \code{bootstrap_method = "simulation"}) and \code{\link{megb}} take in \code{ea_noise_var}. It is the sampling
#' variance of each enumeration area's (EA's) direct value, from one within-EA variance pooled over all EAs and divided
#' by the EA's number of sampled households.
#'
#' @section Household outcomes: Give \code{y}. For EA \eqn{j} with \eqn{n_j} sampled households, weights \eqn{w_i} and
#' weighted mean \eqn{\bar y_j}, the design variance of the mean is
#' \deqn{v_j = \frac{n_j}{n_j - 1} \frac{\sum_i w_i^2 (y_i - \bar y_j)^2}{(\sum_i w_i)^2}.}{v_j = n_j / (n_j - 1) * sum(w^2 (y - ybar_j)^2) / sum(w)^2.}
#'
#' @section Person outcomes: Give \code{count} and \code{persons} for an outcome of persons, such as the number of
#' migrants and the number of members of each household. The direct value is
#' \eqn{\bar y_j = \sum_i w_i c_i / \sum_i w_i m_i}{ybar_j = sum(w c) / sum(w m)} for counts \eqn{c_i} and persons
#' \eqn{m_i}, and
#' \deqn{v_j = \frac{n_j}{n_j - 1} \frac{\sum_i z_i^2}{(\sum_i w_i m_i)^2}, \quad z_i = w_i (c_i - \bar y_j m_i).}{v_j = n_j / (n_j - 1) * sum(z^2) / sum(w m)^2, with z = w (c - ybar_j m).}
#' For a household outcome that describes all members, such as poverty, give the count as the outcome times the
#' household's size. Households with no persons are left out.
#'
#' @section Pooling: The pooled variance of one household is
#' \deqn{u = \sum_j (n_j - 1) n_j v_j / \sum_j (n_j - 1)}{u = sum((n_j - 1) n_j v_j) / sum(n_j - 1)}
#' over the EAs with at least two households, and \eqn{s_j^2 = u / n_j} for every EA, so \eqn{s_j^2 = u} in an EA with one
#' household. The EAs' own \eqn{v_j} are not returned and should not be used as \code{ea_noise_var}. They are very noisy
#' with few households, are zero in many EAs when the outcome is rare, and do not exist with one household.
#'
#' @section Transformed outcomes: \code{ea_noise_var} is on the scale of the model. With
#' \code{transformation = "arcsin"} the model's outcome is \eqn{\arcsin\sqrt{\bar y_j}}{asin(sqrt(ybar_j))}, the transform
#' of the EA's rate. The households' own values must not be transformed. For a 0/1 outcome the transform of a household
#' is 0 or \eqn{\pi/2}{pi/2}, and its variance has nothing to do with that of the transformed rate. The delta method gives
#' the noise variance \eqn{v_j / (4 p_j (1 - p_j))} at the true rate \eqn{p_j}. It cannot be evaluated EA by EA, because it
#' is not defined where the observed rate is 0 or 1. It is therefore pooled as well:
#' \deqn{u = \frac{\sum_j (n_j - 1) n_j v_j}{4 \sum_j (n_j - 1) \{\bar y_j (1 - \bar y_j) + v_j\}}.}{u = sum((n_j - 1) n_j v_j) / (4 sum((n_j - 1) (ybar_j (1 - ybar_j) + v_j))).}
#' Adding \eqn{v_j} corrects \eqn{\bar y_j (1 - \bar y_j)}, which is too small on average when \eqn{n_j} is small. For a
#' 0/1 household outcome with equal weights this gives exactly \eqn{s_j^2 = 1 / (4 n_j)}, the usual variance of an
#' arcsine-transformed rate.
#'
#' The delta method is rough with few households per EA. In a simulation with 4 to 12 households per EA, the average
#' \eqn{s_j^2} was 0.65 to 0.9 times the actual noise variance for rates of 10 to 50 percent, and 1.2 to 3.2 times for
#' rates of 5 percent and less. For a 0/1 household outcome at a rate of 30 percent it was 0.92 times with 20 households. Too
#' large a noise variance makes the estimated EA variance too small, and the intervals too narrow. For rare outcomes
#' \code{transformation = "no"} avoids the approximation.
#'
#' @param data data frame with one row per sampled household.
#' @param ea_id name of the column of \code{data} that identifies the EA. An id must stand for one EA in the whole
#'   sample. Ids that start again in every area must first be combined with the area's id.
#' @param weights name of the column with the household weights. \code{NULL} (the default) gives every household the same
#'   weight.
#' @param y name of the column with the household-level outcome. Leave it out for a person outcome.
#' @param count for a person outcome, name of the column with each household's number of persons who have the outcome (or
#'   the household's sum of a person-level variable).
#' @param persons for a person outcome, name of the column with each household's number of persons.
#' @param transformation the \code{transformation} of the model that the variances are for, \code{"no"} (the default) or
#'   \code{"arcsin"}. See the section on transformed outcomes.
#' @return A data frame with one row per EA, in the order in which the EAs first appear in \code{data}. Its columns are
#'   the EA id (under the name given in \code{ea_id}), \code{n_households}, \code{direct} (the EA's weighted mean or rate,
#'   never transformed) and \code{s2}. The pooled variance of one household is in \code{attr(, "pooled_unit_var")}.
#'   Households with a missing outcome, a weight of 0 or no persons are left out, with a message. An EA that loses all of
#'   its households this way has no direct value and no row in the result, and the message counts these EAs. Leave them out
#'   of the EA-level sample too, which \code{merge()} does by default.
#' @seealso \code{\link{xgb}}, \code{\link{megb}}
#' @examples
#' set.seed(1)
#' hh <- data.frame(ea = rep(1:30, times = rep(c(1, 4, 7), 10)))
#' hh$w <- runif(nrow(hh), 50, 150)
#' hh$size <- sample(1:6, nrow(hh), replace = TRUE)
#' hh$poor <- rbinom(nrow(hh), 1, 0.3)
#' hh$migrants <- rbinom(nrow(hh), hh$size, 0.1)
#'
#' # share of poor households
#' s2 <- ea_noise_variance(hh, ea_id = "ea", weights = "w", y = "poor")
#' head(s2)
#'
#' # share of persons who migrated
#' s2p <- ea_noise_variance(hh, ea_id = "ea", weights = "w", count = "migrants", persons = "size")
#'
#' # The column s2 is then added to the EA-level sample data and named in the call:
#' # smp <- merge(smp, s2[, c("ea", "s2")], by = "ea")
#' # xgb(..., smp_data = smp, sub_domains = "ea", bootstrap_method = "simulation", ea_noise_var = "s2")
#' @export
ea_noise_variance <- function(data, ea_id, weights = NULL, y = NULL, count = NULL, persons = NULL,
                              transformation = c("no", "arcsin")) {
  transformation <- match.arg(transformation)
  if (!is.data.frame(data) || nrow(data) == 0L) stop("data must be a data frame with one row per sampled household.")
  column <- function(name, arg, numeric = TRUE) {
    if (!is.character(name) || length(name) != 1L || !name %in% names(data)) stop(arg, " must name a column of data.")
    v <- data[[name]]
    if (!numeric) return(v)
    if (!is.numeric(v) && !is.logical(v)) stop(arg, ": the column must be numeric.")
    v <- as.numeric(v)
    if (any(is.infinite(v))) stop(arg, ": the column has infinite values.")
    v
  }
  person <- !is.null(count) || !is.null(persons)
  if (person && (is.null(count) || is.null(persons) || !is.null(y)))
    stop("Give y for a household outcome, or count and persons (without y) for a person outcome.")
  if (!person && is.null(y)) stop("Give y for a household outcome, or count and persons for a person outcome.")

  id <- column(ea_id, "ea_id", numeric = FALSE)
  if (ea_id %in% c("n_households", "direct", "s2")) stop("ea_id: rename the column, \"", ea_id, "\" is a column of the result.")
  if (anyNA(id)) stop("ea_id: the column has missing values.")
  w <- if (is.null(weights)) rep(1, nrow(data)) else column(weights, "weights")
  if (anyNA(w) || any(w < 0)) stop("weights: the column must be non-negative, without missing values.")
  # a household outcome is the person formula with one person per household
  num <- if (person) column(count, "count") else column(y, "y")
  m   <- if (person) column(persons, "persons") else rep(1, nrow(data))
  if (any(m < 0, na.rm = TRUE)) stop("persons: the column must be non-negative.")

  first <- !duplicated(id)
  g_all <- match(id, id[first]); n_ea <- sum(first)
  keep <- !is.na(num) & !is.na(m) & w > 0 & m > 0
  if (any(!keep)) {
    n_lost <- n_ea - length(unique(g_all[keep]))
    message("ea_noise_variance(): ", sum(!keep), " of ", length(keep),
            " households left out (missing outcome, weight of 0 or no persons).",
            if (n_lost > 0) paste0(" ", n_lost, " of ", n_ea, " EAs have no other household and are not in the result."))
  }
  g <- factor(g_all[keep], levels = seq_len(n_ea)); w <- w[keep]; num <- num[keep]; m <- m[keep]

  total <- function(x) { s <- tapply(x, g, sum); s[is.na(s)] <- 0; as.numeric(s) }
  n   <- tabulate(g, n_ea)
  den <- total(w * m)
  direct <- ifelse(n > 0, total(w * num) / den, NA_real_)
  z <- w * (num - direct[as.integer(g)] * m)
  many <- n >= 2
  if (!any(many)) stop("No EA has two or more sampled households, so the variance within EAs cannot be estimated.")
  v <- (n / (n - 1) * total(z^2) / den^2)[many]
  k <- n[many] - 1
  unit <- sum(k * n[many] * v) / sum(k)
  if (transformation == "arcsin") {
    p <- direct[many]
    if (any(direct < -1e-9 | direct > 1 + 1e-9, na.rm = TRUE)) stop("transformation = \"arcsin\" needs an outcome that is a rate between 0 and 1.")
    if (unit > 0) unit <- unit * sum(k) / (4 * sum(k * (p * (1 - p) + v)))
  }
  if (unit == 0) warning("The outcome does not vary within any EA, so every s2 is 0.")

  used <- n > 0
  out <- data.frame(id[first][used], n[used], direct[used], unit / n[used], stringsAsFactors = FALSE)
  names(out) <- c(ea_id, "n_households", "direct", "s2")
  attr(out, "pooled_unit_var") <- unit
  out
}
