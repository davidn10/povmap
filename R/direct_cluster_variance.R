# Variance estimation for direct estimates from clustered household surveys.
# These functions implement the linearized (ultimate cluster) variance, the
# rescaled cluster bootstrap and the smoothing for domains with one PSU that
# are used by direct() when var_method is "linearized" or "cluster_bootstrap".


# Indicators that are means of a household level variable, for which the
# linearized variance is available. Returns NULL for other indicators.
dir_linear_variable <- function(indicator_name, y, threshold) {
  if (indicator_name == "Mean") {
    return(y)
  }
  if (indicator_name == "Head_Count") {
    return(as.numeric(y < threshold))
  }
  if (indicator_name == "Poverty_Gap") {
    return((y < threshold) * (threshold - y) / threshold)
  }
  NULL
}


# Resolves the variance method from the arguments of direct().
dir_resolve_var_method <- function(var, var_method, HT, cluster) {
  if (!isTRUE(var)) {
    return("none")
  }
  if (isTRUE(HT)) {
    if (!is.null(var_method) && var_method != "HT") {
      stop(strwrap(prefix = " ", initial = "",
                   "HT = TRUE can only be combined with var_method = 'HT' or
                   var_method = NULL."))
    }
    if (!is.null(cluster)) {
      warning(strwrap(prefix = " ", initial = "",
                      "The Horvitz-Thompson variance treats households as
                      sampled independently. The cluster argument is ignored.
                      Use var_method = 'linearized' to account for
                      clustering."), call. = FALSE)
    }
    return("HT")
  }
  if (!is.null(var_method)) {
    return(var_method)
  }
  if (!is.null(cluster)) {
    return("linearized")
  }
  warning(strwrap(prefix = " ", initial = "",
                  "No cluster (PSU) variable was supplied. The variance is
                  estimated by a household level bootstrap that ignores
                  clustering and can understate the variance of estimates from
                  clustered surveys. Supply cluster to use the linearized
                  variance, or set var_method = 'bootstrap' to keep the
                  household level bootstrap without this warning."),
          call. = FALSE)
  "bootstrap"
}


# Builds the cells used for variance estimation. A cell is a stratum within a
# domain. If a stratum within a domain holds only one PSU, the strata of that
# domain are collapsed, so the domain forms a single cell.
dir_design_cells <- function(domain, cluster, strata) {
  domain <- as.character(domain)
  cluster <- as.character(cluster)
  if (is.null(strata)) {
    strata <- rep("1", length(domain))
  }
  strata <- as.character(strata)
  cell <- paste(domain, strata, sep = ":_:")
  psu <- paste(domain, strata, cluster, sep = ":_:")
  n_psu_cell <- tapply(psu, cell, function(p) length(unique(p)))
  lonely <- n_psu_cell[cell] < 2
  collapse_dom <- unique(domain[lonely])
  collapse <- domain %in% collapse_dom
  cell[collapse] <- domain[collapse]
  psu[collapse] <- paste(domain[collapse], cluster[collapse], sep = ":_:")
  n_psu_dom <- tapply(psu, domain, function(p) length(unique(p)))
  list(cell = cell, psu = psu, n_psu_dom = n_psu_dom,
       collapsed_domains = setdiff(collapse_dom,
                                   names(n_psu_dom)[n_psu_dom < 2]))
}


# Linearized variance of the weighted mean of x in each domain. The PSUs are
# treated as sampled with replacement within each cell (ultimate cluster
# approximation). With correction = "standard", the squared deviations of the
# PSU totals from their cell mean are multiplied by m / (m - 1). This is the
# usual estimator, as in the survey package. With correction = "leverage", the
# multipliers are chosen so that the estimator is unbiased when the PSUs are
# independent, given the PSU shares of the domain weight. See
# dir_leverage_coef(). Returns a named vector over the levels of domain.
dir_linearized_var <- function(x, w, domain, cell, psu,
                               correction = "leverage") {
  dom_levels <- levels(domain)
  dom_chr <- as.character(domain)
  W <- tapply(w, domain, sum)[dom_chr]
  xbar <- (tapply(w * x, domain, sum) / tapply(w, domain, sum))[dom_chr]
  z <- as.vector(w * (x - xbar) / W)
  t_psu <- tapply(z, psu, sum)
  w_psu <- as.vector(tapply(w, psu, sum)[names(t_psu)])
  first <- match(names(t_psu), psu)
  psu_cell <- cell[first]
  psu_dom <- dom_chr[first]
  out <- stats::setNames(rep(NA_real_, length(dom_levels)), dom_levels)
  for (d in unique(psu_dom)) {
    k <- which(psu_dom == d)
    if (length(k) < 2) next
    t <- as.vector(t_psu[k])
    h <- psu_cell[k]
    m_h <- as.vector(table(h)[h])
    dev <- t - stats::ave(t, h)
    g <- m_h / (m_h - 1)
    if (correction == "leverage") {
      g <- dir_leverage_coef(a = w_psu[k] / sum(w_psu[k]), h = h,
                             fallback = g)
    }
    out[d] <- sum(g * dev^2)
  }
  out
}


# Multipliers of the leverage corrected linearized variance for one domain.
# The PSU totals of the linearized variable are t = (I - a 1') t0, where a
# holds the PSU shares of the domain weight and t0 are independent PSU totals
# with variances v. The deviations from the cell means are C t, where C
# centers within cells. The expected squared deviation of PSU c is
# sum_k (C B)[c, k]^2 v_k with B = I - a 1'. The multipliers g solve
# t(M) g = 1 with M = (C B)^2, so that sum(g * deviation^2) has expectation
# sum(v). With equal shares and one cell, g = m / (m - 1). If the system
# cannot be solved or gives a multiplier that is not positive, the fallback
# m / (m - 1) is used.
dir_leverage_coef <- function(a, h, fallback) {
  m <- length(a)
  C <- diag(m) - outer(h, h, "==") / as.vector(table(h)[h])
  B <- diag(m) - outer(a, rep(1, m))
  M <- (C %*% B)^2
  g <- tryCatch(solve(t(M), rep(1, m)), error = function(e) NULL)
  if (is.null(g) || any(!is.finite(g)) || any(g <= 0)) {
    return(fallback)
  }
  as.vector(g)
}


# Sum of the squared PSU shares of the domain weight, for each domain.
dir_share_sq <- function(w, domain, psu) {
  w_psu <- tapply(w, psu, sum)
  dom_psu <- as.character(domain)[match(names(w_psu), psu)]
  W <- tapply(w, domain, sum)[dom_psu]
  tapply(as.vector((w_psu / W)^2),
         factor(dom_psu, levels = levels(domain)), sum)
}


# Household level variance of the weighted mean of x in each domain. The
# households are treated as independent draws and the deviations are centered
# on the domain mean.
dir_household_var <- function(x, w, domain) {
  W <- tapply(w, domain, sum)[as.character(domain)]
  xbar <- (tapply(w * x, domain, sum) /
             tapply(w, domain, sum))[as.character(domain)]
  z <- w * (x - xbar) / W
  n <- tapply(z, domain, length)
  s <- tapply(z^2, domain, sum)
  ifelse(n > 1, n / (n - 1) * s, NA_real_)
}


# Rescaled bootstrap multipliers (Rao and Wu, 1988). In each cell with m units,
# m - 1 units are drawn with replacement and each drawn unit receives the
# multiplier (number of draws) * m / (m - 1). Units in cells with one unit
# keep a multiplier of one. Returns a matrix with one row per unit and B
# columns.
dir_rescaled_multipliers <- function(unit_cell, B) {
  n_unit <- length(unit_cell)
  mult <- matrix(1, nrow = n_unit, ncol = B)
  idx_by_cell <- split(seq_len(n_unit), unit_cell)
  for (idx in idx_by_cell) {
    m <- length(idx)
    if (m < 2) next
    for (b in seq_len(B)) {
      draws <- idx[sample.int(m, m - 1, replace = TRUE)]
      counts <- tabulate(match(draws, idx), nbins = m)
      mult[idx, b] <- counts * m / (m - 1)
    }
  }
  mult
}


# Bootstrap variance of an indicator in each domain from replicate weights.
# mult has one row per household and one column per replicate.
dir_replicate_var <- function(direct_estimator, y, w, domain, mult, threshold,
                              X_calib, totals) {
  dom_levels <- levels(domain)
  B <- ncol(mult)
  idx_by_dom <- split(seq_along(y), domain)
  reps <- matrix(NA_real_, nrow = B, ncol = length(dom_levels))
  for (b in seq_len(B)) {
    wb <- w * mult[, b]
    if (!is.null(X_calib)) {
      pos <- wb > 0
      g <- tryCatch(suppressWarnings(
        calibWeights(X_calib[pos, , drop = FALSE], wb[pos], totals)),
        error = function(e) NULL)
      if (is.null(g)) next
      wb[pos] <- g * wb[pos]
    }
    thr <- threshold
    if (inherits(thr, "function")) {
      pos <- wb > 0
      thr <- thr(y[pos], wb[pos])
    }
    reps[b, ] <- vapply(idx_by_dom, function(i) {
      i <- i[wb[i] > 0]
      if (length(i) == 0) return(NA_real_)
      direct_estimator(y = y[i], weights = wb[i], threshold = thr)
    }, numeric(1))
  }
  list(var = apply(reps, 2, var, na.rm = TRUE),
       n_success = colSums(!is.na(reps)))
}


# Within PSU household variance of the weighted mean of x in each domain. It
# is computed like dir_household_var(), but each household is centered on the
# weighted mean of its own PSU. It measures the variation within PSUs only.
# The degrees of freedom are corrected for the number of PSU means.
dir_within_psu_var <- function(x, w, domain, psu) {
  W <- tapply(w, domain, sum)[as.character(domain)]
  xbar <- (tapply(w * x, psu, sum) / tapply(w, psu, sum))[psu]
  z <- as.vector(w * (x - xbar) / W)
  n <- tapply(z, domain, length)
  m <- tapply(psu, domain, function(p) length(unique(p)))
  s <- tapply(z^2, domain, sum)
  # Centering on m PSU means uses m degrees of freedom. With one PSU this
  # equals the factor n / (n - 1) of dir_household_var().
  ifelse(n > m, n / (n - m) * s, NA_real_)
}


# Pooled multipliers for the smoothing of domains with one PSU. Over the
# domains with two or more PSUs in a group, the multiplier is the sum of the
# clustered variances divided by the sum of the reference variances. Groups
# without such domains use the ratio over all groups.
dir_pooled_ratio <- function(v_clust, v_ref, n_psu, group) {
  group <- as.character(unname(group))
  groups <- unique(group)
  ok <- n_psu >= 2 & is.finite(v_clust) & is.finite(v_ref) & v_ref > 0
  overall <- if (any(ok)) sum(v_clust[ok]) / sum(v_ref[ok]) else NA_real_
  by_group <- vapply(groups, function(g) {
    sel <- ok & group == g
    if (any(sel)) sum(v_clust[sel]) / sum(v_ref[sel]) else overall
  }, numeric(1))
  n_used <- vapply(groups, function(g) sum(ok & group == g), numeric(1))
  names(by_group) <- names(n_used) <- groups
  list(pooled = unname(by_group[group]), by_group = by_group,
       n_used = n_used, overall = overall)
}


# Pooled between PSU variance for the smoothing of domains with one PSU. In a
# domain with two or more PSUs, the clustered variance minus the within PSU
# variance estimates the between PSU variance times the sum of the squared PSU
# shares of the domain weight. Within a group, the pooled between PSU variance
# is the sum of these differences divided by the sum of the squared shares,
# over the domains with two or more PSUs. A domain with one PSU has a share of
# one, so its variance is its household level variance plus the pooled value.
#
# groups is a data frame with one row per domain and one column per level of
# deff_group, from the finest to the coarsest. A pooled value is accepted if
# the contributing domains hold at least min_psu PSUs and the value is
# positive. Otherwise the next coarser level is tried, and finally all
# domains together. If no level qualifies, the value over all domains is
# used, set to zero if negative. Returns the value and the level used for
# each domain.
dir_pooled_between <- function(v_clust, v_within, share_sq, n_psu, groups,
                               min_psu = 20) {
  if (!is.data.frame(groups)) {
    groups <- data.frame(group = as.character(unname(groups)))
  }
  groups$all <- "all"
  ok <- n_psu >= 2 & is.finite(v_clust) & is.finite(v_within) &
    is.finite(share_sq)
  pool <- function(sel) {
    sel <- sel & ok
    if (!any(sel)) return(c(value = NA_real_, n = 0))
    c(value = sum(v_clust[sel] - v_within[sel]) / sum(share_sq[sel]),
      n = sum(n_psu[sel]))
  }
  n_dom <- length(n_psu)
  value <- rep(NA_real_, n_dom)
  level <- rep(NA_character_, n_dom)
  n_used <- rep(NA_real_, n_dom)
  for (d in seq_len(n_dom)) {
    for (lv in names(groups)) {
      p <- pool(groups[[lv]] == groups[[lv]][d])
      if (lv == "all" || (p[["n"]] >= min_psu && is.finite(p[["value"]]) &&
                          p[["value"]] > 0)) {
        value[d] <- max(0, p[["value"]])
        level[d] <- lv
        n_used[d] <- p[["n"]]
        break
      }
    }
  }
  list(pooled = value, level = level, n_psu_used = n_used)
}


# Main function. Returns, for one indicator, a list of the same shape as
# direct_variance(): the point estimates plus varByDomain and varMethod.
direct_variance_cluster <- function(direct_estimator,
                                    indicator_name,
                                    indicator,
                                    y_vec,
                                    weights_vec,
                                    domain,
                                    design_cells,
                                    var_method,
                                    single_psu,
                                    deff_group,
                                    threshold,
                                    multipliers,
                                    X_calib,
                                    totals,
                                    B,
                                    lin_correction = "standard",
                                    smooth_correction = "leverage",
                                    smooth_min_psu = 20) {
  if (!is.data.frame(deff_group)) {
    deff_group <- data.frame(group = as.character(unname(deff_group)))
  }
  dom_levels <- levels(domain)
  n_psu <- as.vector(design_cells$n_psu_dom[dom_levels])
  thr_point <- threshold
  if (inherits(thr_point, "function")) {
    thr_point <- thr_point(y_vec, weights_vec)
  }
  x_lin <- dir_linear_variable(indicator_name, y_vec, thr_point)
  use_lin <- var_method == "linearized" && !is.null(x_lin)
  n_success <- rep(B, length(dom_levels))

  if (use_lin) {
    v_clust <- as.vector(dir_linearized_var(x = x_lin, w = weights_vec,
                                            domain = domain,
                                            cell = design_cells$cell,
                                            psu = design_cells$psu,
                                            correction = lin_correction
                                            )[dom_levels])
    method <- "linearized"
  } else {
    rv <- dir_replicate_var(direct_estimator = direct_estimator, y = y_vec,
                            w = weights_vec, domain = domain,
                            mult = multipliers$psu, threshold = threshold,
                            X_calib = X_calib, totals = totals)
    v_clust <- rv$var
    n_success <- rv$n_success
    method <- "cluster_bootstrap"
  }
  v_clust[n_psu < 2] <- NA_real_

  deff_table <- NULL
  single <- n_psu < 2
  if (any(single) && single_psu == "smooth") {
    psu <- design_cells$psu
    if (!is.null(x_lin)) {
      v_hh <- as.vector(dir_household_var(x_lin, weights_vec,
                                          domain)[dom_levels])
      v_within <- as.vector(dir_within_psu_var(x_lin, weights_vec, domain,
                                               psu)[dom_levels])
    } else {
      boot_hh <- function(mult) {
        dir_replicate_var(direct_estimator = direct_estimator, y = y_vec,
                          w = weights_vec, domain = domain, mult = mult,
                          threshold = threshold, X_calib = X_calib,
                          totals = totals)$var
      }
      v_hh <- boot_hh(multipliers$household)
      v_within <- boot_hh(multipliers$within_psu)
    }
    share_sq <- as.vector(dir_share_sq(weights_vec, domain, psu)[dom_levels])
    # The pooled between PSU variance uses the linearized variance with
    # smooth_correction, which can differ from the reported lin_correction.
    v_pool <- v_clust
    if (use_lin && smooth_correction != lin_correction) {
      v_pool <- as.vector(dir_linearized_var(x = x_lin, w = weights_vec,
                                             domain = domain,
                                             cell = design_cells$cell,
                                             psu = design_cells$psu,
                                             correction = smooth_correction
                                             )[dom_levels])
      v_pool[n_psu < 2] <- NA_real_
    }
    between <- dir_pooled_between(v_clust = v_pool, v_within = v_within,
                                  share_sq = share_sq, n_psu = n_psu,
                                  groups = deff_group, min_psu = smooth_min_psu)
    if (any(single & between$pooled == 0, na.rm = TRUE)) {
      warning(strwrap(prefix = " ", initial = "",
                      paste0("For ", indicator_name, ", the pooled between PSU
                             variance is zero even over all domains. Single
                             PSU domains get only their household level
                             variance.")), call. = FALSE)
    }
    finest <- as.character(unname(deff_group[[1]]))
    deff <- dir_pooled_ratio(v_clust = v_pool, v_ref = v_hh, n_psu = n_psu,
                             group = finest)
    deff1 <- dir_pooled_ratio(v_clust = v_pool, v_ref = v_within,
                              n_psu = n_psu, group = finest)
    v_clust[single] <- v_hh[single] + between$pooled[single]
    first <- !duplicated(finest)
    deff_table <- data.frame(deff_group = finest[first],
                             indicator = indicator_name,
                             between_var = between$pooled[first],
                             pool_level = between$level[first],
                             n_psu_pooled = between$n_psu_used[first],
                             deff = unname(deff$by_group[finest[first]]),
                             deff1 = unname(deff1$by_group[finest[first]]))
  }

  indicator$varByDomain <- data.frame(Domain = dom_levels, var = v_clust)
  indicator$var <- NA_real_
  indicator$varMethod <- method
  indicator$n_success <- n_success
  indicator$deff <- deff_table
  indicator
}
