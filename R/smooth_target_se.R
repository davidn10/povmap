#' Smooth the standard errors of benchmark targets
#'
#' The standard error of a direct estimate rests on the enumeration areas (EAs) sampled in the group. With few of them
#' it is noisy, and by chance it can be far too small. \code{smooth_target_se} replaces the variance of each group with a
#' weighted average of the group's own variance and the variance that a common formula predicts for it. The weights are
#' estimated from the same survey, so there is no cutoff for the number of EAs. The result can be passed to
#' \code{benchmark_target_se} of \code{\link{megb}} and \code{\link{xgb}}, which never smooth the standard errors themselves.
#'
#' @param se named numeric vector of the standard errors of the direct estimates, named by group. Take them from the
#'   estimator that is used for the published direct estimates, such as \code{\link{direct}} with \code{cluster}. Do not
#'   apply a floor or another smoothing to them first. The value of a group without degrees of freedom is not used and
#'   can be \code{NA}.
#' @param smp_data a data frame with the sample, one row per household (not one row per EA).
#' @param y the name of the outcome in \code{smp_data}, such as the 0/1 poverty status, the household's poverty gap, or
#'   consumption.
#' @param group the name of the variable with the benchmark groups.
#' @param cluster the name of the variable with the EAs, or primary sampling units.
#' @param weights the name of the variable with the sampling weights. \code{NULL} means equal weights.
#' @param strata the name of the variable with the sampling strata. \code{NULL} means that every group is one stratum.
#' @param estimate optional named numeric vector of the direct estimates. The default is the weighted mean of \code{y}
#'   in each group.
#' @param model_rate optional named numeric vector, only for an outcome between 0 and 1: the rate that a model predicts for each
#'   group from its covariates, such as the population-weighted mean over the group of the estimates of \code{\link{megb}}
#'   before benchmarking (column \code{Mean} of \code{ind}, from a fit without \code{benchmark}). See Details.
#' @param bounded logical. \code{TRUE} for an outcome between 0 and 1, \code{FALSE} for an outcome in levels, whose
#'   group means must be positive. \code{NULL}, the default, means \code{TRUE} if all values of \code{y} lie between 0 and 1.
#'
#' @details
#' Let \eqn{m} be the direct estimate of a group, \eqn{V} its variance, \eqn{d} its degrees of freedom and \eqn{n} its
#' effective number of households. \eqn{d} is the number of sampled EAs minus the number of sampled strata in the group,
#' and \eqn{n = (\sum w)^2 / \sum w^2}.
#'
#' \emph{Formula value.} It is \eqn{V_0 = c q / n}. For an outcome in levels \eqn{q = m^2}, which gives all groups the same
#' coefficient of variation per household. For an outcome between 0 and 1, \eqn{q} estimates \eqn{\mu (1 - \mu)}, where
#' \eqn{\mu} is the true mean. The constant \eqn{c = \sum d n V / \sum d q} is pooled over the groups, for each outcome
#' separately, with \eqn{V = 0} for a group at exactly 0 or 1. It holds the design effect and, for a poverty gap, the lower variance of an outcome that is not 0/1.
#'
#' \emph{Mean inside q.} With few EAs, \eqn{m (1 - m)} is itself noisy, and it is zero when \eqn{m} is 0 or 1. For an outcome
#' between 0 and 1 the true means are therefore given a beta prior with mean \eqn{M}, the overall mean, and weight
#' \eqn{k = 1 / \rho - 1}, where \eqn{\rho} is the variance of the true means between groups as a share of \eqn{M (1 - M)},
#' estimated by moments. With \eqn{n_e = n / c}, where this \eqn{c} uses \eqn{q = m (1 - m)}, the posterior mean is \eqn{m' = (n_e m + k M) / (n_e + k)} and
#' \eqn{q = m' (1 - m') (n_e + k) / (n_e + k + 1)}. A group at exactly 0 or 1 thus gets a positive standard error.
#'
#' \emph{Model rates.} The sample alone cannot tell a group whose true rate is close to 0 or 1 from a group that got such an
#' estimate by chance. The pull of \eqn{m} to the overall mean \eqn{M} is then too strong for the first group, and its standard error
#' is too large. This matters most when a few groups are truly close to 0 or 1 and the others are not. With \code{model_rate}, the true
#' mean of a group comes from a beta prior around its model rate with probability \eqn{\pi}, and from the prior around \eqn{M} otherwise.
#' Models with regularized trees squeeze their predictions toward the middle, so the model rates are first recalibrated to
#' \eqn{p' = plogis(a + b \, logit(p))}, with \eqn{b} between 1 and 6 and \eqn{a} such that their mean is \eqn{M}. \eqn{\pi}, \eqn{b} and the
#' weight of the model rate are averaged over a grid, weighted by the likelihood of the direct estimates of all groups. A
#' model that predicts badly thus gets little weight, and so does the prediction of a single group that its direct estimate
#' contradicts. Only \eqn{q} changes. Liu, Lahiri and Kalton (2014) also write the sampling variance of a proportion as a function of
#' a true rate that is linked to covariates. For a benchmarked model of an outcome between 0 and 1, supplying \code{model_rate} is
#' the recommended use.
#'
#' \emph{Limits near 0 and 1.} The standard errors of groups that are truly close to 0 or 1 can still be too large, above all when the
#' covariates do not show which groups these are. The model rates come from the same survey as the direct estimates, so they are not
#' independent evidence. For a common outcome, a group that is near a bound only by chance can get a somewhat smaller standard
#' error than without \code{model_rate}. In simulations its coverage was up to 3 percentage points lower.
#'
#' \emph{Weighted average.} The true variances are given a scaled inverse chi-square prior with mean \eqn{V_0}. The
#' posterior mean is
#' \deqn{(d_0 V_0 + d_e V) / (d_0 + d_e),}
#' with \eqn{d_e} the effective degrees of freedom of \eqn{V}.
#' \eqn{d_0} says how closely the true variances follow the formula, in degrees of freedom. It is estimated by maximum
#' likelihood from the ratios \eqn{V / V_0}, which follow a scaled F distribution under this prior. If the ratios vary no more
#' than chance explains, \eqn{d_0} is infinite and every group gets the formula value. If they vary much more, \eqn{d_0} is
#' small and groups with many EAs keep their own variance.
#'
#' \emph{Relation to the literature.} The chi-square model for \eqn{V} and the inverse gamma prior for the true variances are
#' those of the area-level models of You and Chapman (2006), Dass et al. (2012) and Sugasawa et al. (2017). The last of these
#' also has a prior mean that is inversely proportional to the sample size. The weighted average and the F distribution of the
#' ratios are as in Smyth (2004). Two things differ here. \eqn{d_0} is estimated by maximum likelihood, not from the log
#' variances, and the prior mean holds \eqn{q}. \eqn{d} is a rough value for a clustered sample, for which there is no
#' established theory. In simulations, halving or doubling it changed the error of the standard errors little.
#'
#' \emph{Effective degrees of freedom.} When an outcome is rare or nearly universal, few EAs hold any of the rare cases, and
#' \eqn{V} is much noisier than \eqn{d} says. For \eqn{a} EAs whose contributions have excess kurtosis \eqn{\gamma}, the
#' relative variance of \eqn{V} is about \eqn{2 / d + \gamma / a}. A chi-square distribution with the same relative variance
#' (Satterthwaite, 1946) has \eqn{d_e = d / (1 + \gamma d / (2 a))}. For an outcome between 0 and 1, \eqn{\gamma} is set to that of
#' a proportion, \eqn{(1 - 6 q) / (q h)} or 0 if this is negative, with \eqn{h = n / (c a)} the effective number of households per
#' EA, not below 1. For an outcome in levels \eqn{d_e = d}. For common outcomes \eqn{d_e} is close to \eqn{d}.
#'
#' \emph{Special cases.} A group with a single EA per stratum has \eqn{d = 0} and gets the formula value, so the value that
#' \code{\link{direct}} gives to single EA groups is not used and is not corrected twice. A group at exactly 0 or 1 has a
#' direct variance of zero that says nothing about its error, and it gets the formula value too. With only one group, the
#' formula reproduces the group's own variance and nothing changes. The result is rough with two to five groups, but it was
#' still closer to the actual error than the direct standard error in simulations.
#'
#' The rule assumes that, given the mean and the sample size, the design effect of a group is not related to its number of
#' EAs. If groups with few EAs are truly more homogeneous than others, their standard errors come out too large, and too
#' small in the opposite case. A formula with an estimated power of \eqn{n} did worse in simulations, also with few groups.
#'
#' @return A list with
#'   \item{\code{se}}{the smoothed standard errors, a named vector for \code{benchmark_target_se}.}
#'   \item{\code{table}}{a data frame with one row per group: the estimate, the numbers of EAs and strata, \code{df},
#'     the effective degrees of freedom (\code{df_eff}), \code{n_eff}, the standard error supplied (\code{se_direct}), the formula value (\code{se_formula}), the weight of the
#'     group's own variance (\code{weight_direct}), the result (\code{se}), \code{ratio} (\code{se / se_direct}) and
#'     \code{note}. With \code{model_rate} also \code{model_rate} and \code{weight_model}, the probability that the group's rate comes from
#'     the prior around its model rate.}
#'   \item{\code{prior}}{\code{c}, \code{d0}, and for an outcome between 0 and 1 also \code{M}, \code{rho} and \code{k}. With \code{model_rate}
#'     also \code{share_model} (\eqn{\pi}), \code{k_model}, the weight of the model rates in effective households, and \code{slope} (\eqn{b}).}
#' @references
#' Dass, S. C., Maiti, T., Ren, H. and Sinha, S. (2012). Confidence Interval Estimation of Small Area Parameters Shrinking
#' Both Means and Variances. Survey Methodology, 38(2), 173-187. \cr \cr
#' Liu, B., Lahiri, P. and Kalton, G. (2014). Hierarchical Bayes Modeling of Survey-Weighted Small Area Proportions. Survey
#' Methodology, 40(1), 1-13. \cr \cr
#' Satterthwaite, F. E. (1946). An Approximate Distribution of Estimates of Variance Components. Biometrics Bulletin, 2(6),
#' 110-114. \cr \cr
#' Smyth, G. K. (2004). Linear Models and Empirical Bayes Methods for Assessing Differential Expression in Microarray
#' Experiments. Statistical Applications in Genetics and Molecular Biology, 3(1), Article 3. \cr \cr
#' Sugasawa, S., Tamae, H. and Kubokawa, T. (2017). Bayesian Estimators for Small Area Models Shrinking Both Means and
#' Variances. Scandinavian Journal of Statistics, 44(1), 150-167. \cr \cr
#' You, Y. and Chapman, B. (2006). Small Area Estimation Using Area Level Models and Estimated Sampling Variances. Survey
#' Methodology, 32(1), 97-103.
#' @seealso \code{\link{direct}}, \code{\link{megb}}, \code{\link{xgb}}
#' @examples
#' set.seed(1)
#' n_ea <- rep(c(3, 5, 8, 12, 20, 30), 2)
#' ea <- rep(seq_len(sum(n_ea)), each = 10)
#' state <- rep(rep(sprintf("s%02d", seq_along(n_ea)), n_ea), each = 10)
#' poor <- rbinom(length(ea), 1, plogis(-1 + rnorm(sum(n_ea), 0, 0.6)[ea]))
#' smp <- data.frame(state, ea, poor)
#' p_ea <- tapply(smp$poor, smp$ea, mean)
#' s_ea <- tapply(smp$state, smp$ea, function(x) x[1])
#' se <- tapply(p_ea, s_ea, sd) / sqrt(tapply(p_ea, s_ea, length))
#' fit <- smooth_target_se(se, smp, y = "poor", group = "state", cluster = "ea")
#' fit$table
#' fit$prior
#'
#' # With the rates that a model predicts for the states. Here they are made up.
#' model_rate <- tapply(p_ea, s_ea, mean) * 0.5 + mean(p_ea) * 0.5
#' smooth_target_se(se, smp, y = "poor", group = "state", cluster = "ea", model_rate = model_rate)$table
#'
#' \dontrun{
#' # The recommended use with megb(). ea_data holds one row per EA, smp one row per household, and pop the population with
#' # its areas ("area"), states and population weights ("pop_size").
#' m0 <- megb(poor ~ x1 + x2, smp_data = ea_data, pop_data = pop, domains = "area", smp_weights = "weight",
#'            pop_weights = "pop_size", mse = FALSE)                                  # not benchmarked
#' size <- tapply(pop$pop_size, pop$area, sum)[as.character(m0$ind$Domain)]
#' state_of <- pop$state[match(m0$ind$Domain, pop$area)]
#' rate <- pmin(pmax(m0$ind$Mean, 0), 1)
#' model_rate <- tapply(rate * size, state_of, sum) / tapply(size, state_of, sum)
#' target_se <- smooth_target_se(se, smp, y = "poor", group = "state", cluster = "ea", weights = "weight",
#'                               model_rate = model_rate)$se
#' # Then megb(..., benchmark = target, benchmark_level = "state", benchmark_target_se = target_se)
#' }
#' @export
smooth_target_se <- function(se, smp_data, y, group, cluster, weights = NULL, strata = NULL, estimate = NULL,
                             bounded = NULL, model_rate = NULL) {
  smp_data <- as.data.frame(smp_data)
  for (v in c(y, group, cluster, weights, strata))
    if (!v %in% names(smp_data)) stop("smooth_target_se: '", v, "' is not a variable of smp_data.", call. = FALSE)
  if (is.null(names(se))) stop("smooth_target_se: se must be a named vector, named by group.", call. = FALSE)
  if (anyDuplicated(names(se))) stop("smooth_target_se: se has duplicated names.", call. = FALSE)
  yv <- as.numeric(smp_data[[y]])
  w <- if (is.null(weights)) rep(1, length(yv)) else as.numeric(smp_data[[weights]])
  g <- as.character(smp_data[[group]])
  if (anyNA(smp_data[[cluster]]) || (!is.null(strata) && anyNA(smp_data[[strata]])))
    stop("smooth_target_se: cluster and strata must not be missing.", call. = FALSE)
  use <- is.finite(yv) & is.finite(w) & w > 0 & !is.na(g)
  lev <- names(se)
  miss <- setdiff(lev, unique(g[use]))
  if (length(miss)) stop("smooth_target_se: no sampled household for group(s) ", paste(utils::head(miss, 10), collapse = ", "),
                         ". Leave them out of se.", call. = FALSE)
  use <- use & g %in% lev
  yv <- yv[use]; w <- w[use]; gf <- factor(g[use], lev)
  st <- if (is.null(strata)) rep(1L, length(yv)) else as.integer(factor(smp_data[[strata]][use]))
  psu <- as.integer(factor(smp_data[[cluster]][use]))
  sw <- as.numeric(rowsum(w, gf))
  n_eff <- sw^2 / as.numeric(rowsum(w^2, gf))
  count <- function(u) as.numeric(table(gf[!duplicated(u)]))
  n_strata <- count(data.frame(gf, st)); n_ea <- count(data.frame(gf, st, psu))   # EA codes may repeat across strata
  if (all(n_ea >= as.numeric(table(gf))))
    warning("smooth_target_se: no EA has more than one row. smp_data must have one row per household, not per EA.", call. = FALSE)
  if (is.null(bounded)) bounded <- all(yv >= 0 & yv <= 1)
  m <- if (is.null(estimate)) as.numeric(rowsum(w * yv, gf)) / sw else {
    if (!all(lev %in% names(estimate))) stop("smooth_target_se: estimate has no value for some groups of se.", call. = FALSE)
    as.numeric(estimate[lev])
  }
  if (anyNA(m) || (bounded && any(m < 0 | m > 1)) || (!bounded && any(m <= 0)))
    stop("smooth_target_se: the direct estimates must be ", if (bounded) "between 0 and 1." else "positive for an outcome in levels.",
         call. = FALSE)
  if (!is.null(model_rate)) {
    if (!bounded) stop("smooth_target_se: model_rate is only for an outcome between 0 and 1.", call. = FALSE)
    if (!all(lev %in% names(model_rate))) stop("smooth_target_se: model_rate has no value for some groups of se.", call. = FALSE)
    model_rate <- as.numeric(model_rate[lev])
    if (any(!is.finite(model_rate) | model_rate < 0 | model_rate > 1))
      stop("smooth_target_se: model_rate must lie between 0 and 1.", call. = FALSE)
  }
  df <- n_ea - n_strata
  r <- .smooth_variance(m, as.numeric(se)^2, n_eff, df, bounded, n_ea, model_rate)
  out <- stats::setNames(sqrt(r$v), lev)
  note <- ifelse(df == 0, "no degrees of freedom, formula value", ifelse(r$bound, "estimate at 0 or 1, formula value", ""))
  tab <- data.frame(group = lev, estimate = m, n_ea = n_ea, n_strata = n_strata, df = df, df_eff = r$df_eff, n_eff = n_eff,
                          se_direct = as.numeric(se), se_formula = sqrt(r$v0), weight_direct = r$weight, se = as.numeric(out),
                          ratio = as.numeric(out) / as.numeric(se), note = note, stringsAsFactors = FALSE)
  if (!is.null(model_rate)) { tab$model_rate <- model_rate; tab$weight_model <- r$weight_model }
  list(se = out, table = tab, prior = r$prior)
}

# Empirical Bayes variances of direct estimates, see smooth_target_se(). m: estimates, v: variances, n: effective numbers of
# households, df: degrees of freedom of v, n_ea: numbers of EAs, p: rates predicted by a model or NULL, all by group.
.smooth_variance <- function(m, v, n, df, bounded, n_ea = df + 1, p = NULL) {
  bound <- bounded & (m <= 1e-7 | m >= 1 - 1e-7)
  own <- df > 0 & !bound                                       # groups whose own variance counts
  if (any(own & !(is.finite(v) & v >= 0)))
    stop("smooth_target_se: se must be finite and not negative in groups with degrees of freedom and an estimate strictly between the bounds.",
         call. = FALSE)
  if (!any(own & v > 0)) stop("smooth_target_se: no group has a direct variance to learn from.", call. = FALSE)
  q <- if (bounded) m * (1 - m) else m^2
  cc <- sum((df * n * v)[own]) / sum((df * q)[own])
  prior <- list(c = cc); weight_model <- NULL
  if (bounded && length(m) > 1) {
    ne <- n / cc; N <- sum(ne); M <- sum(ne * m) / N
    h <- 1 - ne / N
    rho <- (sum(ne * (m - M)^2) / (M * (1 - M)) - sum(h)) / sum(h * pmax(ne - 1, 0))
    rho <- if (is.finite(rho)) min(max(rho, 1e-3), 0.5) else 0.5
    k <- 1 / rho - 1
    mp <- (ne * m + k * M) / (ne + k)
    q <- mp * (1 - mp) * (ne + k) / (ne + k + 1)
    if (!is.null(p)) { mix <- .smooth_model_rate(m, ne, M, k, p); q <- mix$q; weight_model <- mix$weight }
    # c again with the q now used, over every group with degrees of freedom. At 0 or 1 the direct variance is 0.
    pool <- df > 0
    cc <- sum((df * n * ifelse(bound, 0, v))[pool]) / sum((df * q)[pool])
    prior <- list(c = cc, M = M, rho = rho, k = k)
    if (!is.null(p)) prior <- c(prior, mix$prior)
  }
  v0 <- cc * q / n
  # Satterthwaite degrees of freedom. The EA contributions to a proportion have excess kurtosis (1 - 6 q) / (q h), with h the
  # effective number of households per EA, so v is much noisier than df says when the outcome is rare.
  kurt <- if (bounded) pmax(1 - 6 * q, 0) / (q * pmax(n / (cc * n_ea), 1)) else 0
  df_eff <- df / (1 + kurt * df / (2 * n_ea))
  # Marginal likelihood of v / v0: s2 F(df, nu) with nu = d0 + 2 and s2 = d0 / nu, so that the prior mean of the variance is v0.
  # A variance of exactly 0 (EAs with equal means by chance) has no density and is left out here only.
  lik <- own & v > 0; r <- (v / v0)[lik]; dfo <- df_eff[lik]
  nll <- function(x) {                                         # x = 1 / (1 + d0), 0 for d0 = Inf
    if (x < 1e-6) return(-sum(stats::dchisq(r * dfo, dfo, log = TRUE) + log(dfo)))
    d0 <- 1 / x - 1; s2 <- d0 / (d0 + 2)
    -sum(stats::df(r / s2, dfo, d0 + 2, log = TRUE) - log(s2))
  }
  d0 <- Inf
  if (sum(lik) > 1) {
    gx <- 1 / (1 + c(Inf, 1000, 200, 80, 40, 24, 16, 12, 8, 6, 4, 3, 2, 1.5, 1)); val <- vapply(gx, nll, 0)
    i <- which.min(val)
    if (i > 1) d0 <- 1 / stats::optimize(nll, gx[c(i - 1, min(i + 1, length(gx)))])$minimum - 1
  }
  weight <- ifelse(own, if (is.finite(d0)) df_eff / (d0 + df_eff) else 0, 0)
  if (length(m) == 1L) weight <- 1                             # one group: the formula is its own variance
  out <- v0 * (1 - weight); out[own] <- out[own] + (weight * v)[own]
  list(v = out, v0 = v0, weight = weight, df_eff = df_eff, bound = bound, prior = c(prior, list(d0 = d0)),
       weight_model = weight_model)
}

# Posterior means of mu (1 - mu) when the rate mu of a group comes from beta(p', k_model) with probability share_model, and from
# beta(M, k) otherwise. p' = plogis(a + slope logit(p)) is the recalibrated model rate, with a such that the mean of p' equals M.
# share_model, k_model and slope are averaged over a grid, with the marginal likelihood of all groups as weights, because few
# groups say little about them. ne: effective numbers of households over the design effect.
.smooth_model_rate <- function(m, ne, M, k, p) {
  a <- ne * m; b <- ne * (1 - m)
  clip <- function(x) pmin(pmax(x, 1e-3), 1 - 1e-3)
  ll <- function(mu, k) lbeta(a + k * mu, b + k * (1 - mu)) - lbeta(k * mu, k * (1 - mu))
  pq <- function(mu, k) { r <- (a + k * mu) / (ne + k); r * (1 - r) * (ne + k) / (ne + k + 1) }
  recalibrate <- function(slope) {
    x <- slope * stats::qlogis(clip(p))
    gap <- function(a0) sum(ne * stats::plogis(a0 + x)) / sum(ne) - clip(M)
    clip(stats::plogis(stats::uniroot(gap, c(-60, 60), tol = 1e-8)$root + x))
  }
  share <- seq(0, 1, 0.1)
  g <- expand.grid(k1 = exp(seq(0, log(500), length.out = 16)), slope = c(1, 1.5, 2, 3, 4, 6))
  pc <- vapply(unique(g$slope), recalibrate, numeric(length(p)))
  l0 <- ll(M, k); q0 <- pq(M, k)
  z <- lapply(seq_len(nrow(g)), function(i) {
    pi <- pc[, match(g$slope[i], unique(g$slope))]; l1 <- ll(pi, g$k1[i]); mx <- pmax(l0, l1)
    e0 <- outer(exp(l0 - mx), 1 - share); e1 <- outer(exp(l1 - mx), share); d <- e0 + e1
    list(l = sum(mx) + colSums(log(d)), w = e1 / d, q = (e0 * q0 + e1 * pq(pi, g$k1[i])) / d)
  })
  l <- unlist(lapply(z, `[[`, "l")); w <- exp(l - max(l)); w <- w / sum(w)
  avg <- function(what) as.vector(do.call(cbind, lapply(z, `[[`, what)) %*% w)
  each <- function(x) rep(x, each = length(share))
  list(q = avg("q"), weight = avg("w"),
       prior = list(share_model = sum(w * rep(share, nrow(g))), k_model = exp(sum(w * each(log(g$k1)))), slope = sum(w * each(g$slope))))
}
