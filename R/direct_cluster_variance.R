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
# approximation). Returns a named vector over the levels of domain.
dir_linearized_var <- function(x, w, domain, cell, psu) {
  dom_levels <- levels(domain)
  W <- tapply(w, domain, sum)[as.character(domain)]
  xbar <- (tapply(w * x, domain, sum) /
             tapply(w, domain, sum))[as.character(domain)]
  z <- w * (x - xbar) / W
  t_psu <- tapply(z, psu, sum)
  psu_cell <- cell[match(names(t_psu), psu)]
  psu_dom <- as.character(domain)[match(names(t_psu), psu)]
  m <- tapply(t_psu, psu_cell, length)[psu_cell]
  tbar <- tapply(t_psu, psu_cell, mean)[psu_cell]
  contrib <- ifelse(m > 1, m / (m - 1) * (t_psu - tbar)^2, NA_real_)
  tapply(contrib, factor(psu_dom, levels = dom_levels), sum)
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


# Pooled design effect for the smoothing of domains with one PSU. The design
# effect of each domain with two or more PSUs is the ratio of its clustered
# variance to its household level variance. The domain design effects are
# averaged with weights equal to the number of PSUs minus one, within each
# group of deff_group. Groups without a domain with two or more PSUs use the
# average over all such domains.
dir_pooled_deff <- function(v_clust, v_hh, n_psu, group) {
  ok <- n_psu >= 2 & is.finite(v_clust) & is.finite(v_hh) & v_hh > 0
  deff <- v_clust / v_hh
  wt <- n_psu - 1
  overall <- if (any(ok)) sum(wt[ok] * deff[ok]) / sum(wt[ok]) else NA_real_
  pooled <- vapply(group, function(g) {
    sel <- ok & group == g
    if (any(sel)) sum(wt[sel] * deff[sel]) / sum(wt[sel]) else overall
  }, numeric(1))
  list(pooled = pooled, overall = overall)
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
                                    B) {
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
                                            psu = design_cells$psu)[dom_levels])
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
    if (!is.null(x_lin)) {
      v_hh <- as.vector(dir_household_var(x_lin, weights_vec,
                                          domain)[dom_levels])
    } else {
      v_hh <- dir_replicate_var(direct_estimator = direct_estimator,
                                y = y_vec, w = weights_vec, domain = domain,
                                mult = multipliers$household,
                                threshold = threshold, X_calib = X_calib,
                                totals = totals)$var
    }
    pd <- dir_pooled_deff(v_clust = v_clust, v_hh = v_hh, n_psu = n_psu,
                          group = deff_group)
    v_clust[single] <- pd$pooled[single] * v_hh[single]
    deff_table <- data.frame(Domain = dom_levels, deff_group = deff_group,
                             n_psu = n_psu, pooled_deff = pd$pooled)
  }

  indicator$varByDomain <- data.frame(Domain = dom_levels, var = v_clust)
  indicator$var <- NA_real_
  indicator$varMethod <- method
  indicator$n_success <- n_success
  indicator$deff <- deff_table
  indicator
}
