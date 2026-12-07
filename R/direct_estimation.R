#' Direct estimation of disaggregated indicators
#'
#' Function \code{direct} estimates indicators only based on sample information.
#' The variance can be estimated by a linearized (ultimate cluster) estimator,
#' by a cluster bootstrap, by a household level naive or calibrated bootstrap,
#' or by a Horvitz-Thompson approximation. The estimation is adapted from the
#' estimation of direct indicators in package \pkg{laeken},\pkg{SAE}, and
#' \pkg{UPSvarApprox}.
#'
#' @param y a character string indicating the variable that is used for
#' estimating the indicators. The variable must be contained in the sample data.
#' @param smp_data survey data containing variable y as well as sampling
#' domains, and weights if selected.
#' @param smp_domains a character containing the name of a variable
#' that indicates domains in the sample data. The variable must be numeric or a
#' factor.
#' @param weights a character string containing the name of a variable for
#' the sampling weights in the sample data. This argument is optional and defaults
#' to \code{NULL}.
#' @param design an older name for \code{strata}. It is used as \code{strata}
#' when \code{strata} is \code{NULL}. Defaults to \code{NULL}.
#' @param threshold a number defining a threshold. Alternatively, a threshold may
#' be defined as a \code{function} of \code{y} and \code{weights} returning a
#' numeric value. Such a function will be evaluated once for the point
#' estimation and in each iteration of the parametric bootstrap. See Example 2
#' for using a function as threshold.  A threshold is needed for calculation e.g.
#' of head count ratios and poverty gaps. The argument defaults to \code{NULL}.
#' In this case, the threshold is set to 60\% of the median of the variable that
#' is selected as \code{y} similarly to the at-risk-of-poverty rate used in the
#' EU (see also \cite{Social Protection Committee 2001}). However, any desired
#' threshold can be chosen.
#' @param var if \code{TRUE}, estimates for the variance are calculated using a
#' naive or calibrated bootstrap. Defaults to \code{FALSE}.
#' @param boot_type a character string containing the name of the bootstrap
#' specification. Either a \code{"naive"} or a \code{"calibrate"} bootstrap can
#' be used. See also \code{\link[laeken]{bootVar}}. Defaults to \code{naive}.
#' @param B a number determining the number of bootstrap populations for the
#' bootstrap variance. Defaults to \code{50}.
#' @param seed an integer to set the seed for the random number generator. Random
#' number generation is used in the bootstrap approach. If seed is set to
#' \code{NULL}, seed is chosen randomly. Defaults to \code{123}.
#' @param X_calib a numeric matrix including calibration variables if the calibrated
#' bootstrap is chosen. Defaults to NULL.
#' @param totals a numeric vector providing the population totals if the calibrated
#' bootstrap is chosen. If a vector is chosen, the length of the vector needs to
#' equal the number of columns in X_calib. Defaults to \code{NULL}. In this case,
#' the sampling weights are used to calculate the totals.
#' @param custom_indicator a list of functions containing the indicators to be
#' calculated additionally. Such functions must and must only depend on the
#' target variable \code{y}, the \code{weights} and the
#' \code{threshold} (numeric value) (see Example 3) even though some arguments
#' might not be used in the additional function. Defaults to \code{NULL}.
#' @param HT if TRUE use Horvitz Thompson estimator. Setting \code{var_method}
#' to \code{"HT"} has the same effect.
#' @param HTmethod a string indicating the method to be used to estimate the variance 
#' when HT=TRUE. Options are "Simple","Hajek","Deville2","Deville3","Brewer1","Rosen", 
#' and "FixedPoint". Defaults to "Simple", which is taken from the R \pkg{SAE} package
#' and assumes that units are sampled independently and that the population size equals the sum
#' of the sampling weights. Other options are taken from the "class 2" options in the 
#' \pkg{UPSvarApprox} package and documented there. For the mean, the head
#' count ratio and the poverty gap, the formula is applied to the household
#' variable centered on the domain mean, so it estimates the variance of a
#' domain mean or rate. It treats households as sampled independently and does
#' not account for clustering.
#' @param cluster a character string with the name of the variable that
#' identifies the primary sampling units (PSUs) in the sample data. When it is
#' supplied, the variance accounts for the clustering of households within
#' PSUs. Defaults to \code{NULL}.
#' @param strata a character string with the name of the variable that
#' identifies the sampling strata. It is used only by the linearized variance
#' and the cluster bootstrap. Defaults to \code{NULL}.
#' @param var_method a character string that selects the variance estimator.
#' \code{"linearized"} uses the linearized (ultimate cluster) variance for the
#' mean, the head count ratio and the poverty gap, and the cluster bootstrap for
#' the other indicators. \code{"cluster_bootstrap"} uses the cluster bootstrap
#' for all indicators. \code{"bootstrap"} uses the household level bootstrap
#' selected by \code{boot_type}, which ignores clustering. \code{"HT"} uses the
#' Horvitz-Thompson approximation selected by \code{HTmethod}. Defaults to
#' \code{NULL}. In this case, \code{"linearized"} is used when \code{cluster}
#' is supplied. Otherwise \code{"bootstrap"} is used with a warning that
#' clustering is ignored. See Details.
#' @param single_psu a character string that sets the treatment of domains with
#' a single PSU under the linearized variance and the cluster bootstrap. With
#' \code{"smooth"}, the variance is the household level variance of the domain
#' plus a pooled between PSU variance. See Details. With \code{"na"}, the
#' variance is \code{NA}. Defaults to \code{"smooth"}.
#' @param deff_group a character vector with the names of one or more
#' variables, such as zone and region, within which the between PSU variance is
#' pooled for the smoothing of single PSU domains. Give them from the finest to
#' the coarsest level. Each variable must be constant within each domain. If
#' the pool at one level is too small or not positive, the next coarser level
#' is used, and finally all domains. Defaults to \code{NULL}. In this case, the
#' pool covers all domains.
#' @param smooth_min_psu the smallest number of PSUs, in the domains with two
#' or more PSUs, that a pool must hold to be used for smoothing. Defaults to
#' 20.
#' @param lin_correction a character string that sets the factor applied to
#' the PSU deviations in the linearized variance that is reported for domains
#' with two or more PSUs. \code{"standard"} uses m / (m - 1), as in the
#' \pkg{survey} package. \code{"leverage"} uses the leverage correction
#' described in Details. Defaults to \code{"standard"}.
#' @param smooth_correction a character string that sets the same factor for
#' the linearized variances that are pooled to smooth single PSU domains.
#' Defaults to \code{"leverage"}.
#' @param na.rm if \code{TRUE}, observations with \code{NA} values are deleted
#' from the sample data. Defaults to \code{FALSE}.
#' @return An object of class "direct", "emdi" that provides direct estimators
#' for regional disaggregated indicators and optionally corresponding variance
#' estimates. Several generic functions have methods for the
#' returned object. For a full list and descriptions of the components of objects
#' of class "emdi", see \code{\link{povmapObject}}. The object also holds
#' \code{var_method}, the variance method that was used, and \code{deff}, a
#' data frame with the pooled between PSU variance \code{between_var}, the
#' level of \code{deff_group} it was pooled at, the number of PSUs in the
#' pool, and the design effects \code{deff} and \code{deff1}, by group of the
#' finest level of \code{deff_group} and indicator, when single PSU domains
#' were smoothed.
#' @details The set of predefined indicators includes the mean, median, four
#' further quantiles (10\%, 25\%, 75\% and 90\%), head count ratio, poverty gap,
#' Gini coefficient and the quintile share ratio.
#'
#' The linearized variance treats each domain as a separate population. In
#' domain d with weight total \eqn{W_d} and weighted mean \eqn{\bar y_d}, each
#' household gets \eqn{z_i = w_i (y_i - \bar y_d) / W_d}. The PSU totals
#' \eqn{t_c} of \eqn{z_i} are compared with their stratum mean
#' \eqn{\bar t_h}, and the variance is
#' \eqn{\sum_h \sum_{c \in h} g_c (t_c - \bar t_h)^2}. PSUs are treated as
#' sampled with replacement. This is the ultimate cluster approximation. If a
#' stratum within a domain holds a single PSU, the strata of that domain are
#' collapsed. The threshold is treated as fixed.
#'
#' With \code{lin_correction = "standard"}, \eqn{g_c = m_h / (m_h - 1)}, where
#' \eqn{m_h} is the number of PSUs in the stratum. This gives the same result
#' as \code{survey::svyby} with \code{svymean} when PSUs and strata are
#' nested within domains. The factor is exact only when all PSUs carry the
#' same share of the domain weight. Otherwise the estimator is biased
#' downward, because a PSU with a large share pulls the domain mean toward
#' itself. With \code{lin_correction = "leverage"}, the factors \eqn{g_c}
#' remove this bias. Let \eqn{a_c} be the share of PSU c in the domain weight.
#' Then \eqn{t = (I - a 1') t^0}, where \eqn{t^0} are the PSU totals around
#' the true mean, with variances \eqn{v_c}. Let C center within strata and
#' \eqn{M = (C (I - a 1'))^2}, squared element by element. Then the expected
#' squared deviation of PSU c is \eqn{\sum_k M_{ck} v_k}. The factors solve
#' \eqn{M' g = 1}, so the estimator is unbiased for \eqn{\sum_c v_c} when
#' PSUs are independent. With equal shares and no strata, \eqn{g_c = m / (m -
#' 1)}. If the system has no positive solution, the standard factors are used.
#' This follows the idea of the bias reduced linearization of Bell and
#' McCaffrey (2002). In simulations with unequal PSU sizes and weights, the
#' standard estimator was 10 to 13 percent too low and the leverage corrected
#' estimator was unbiased. Variances that are used as sampling variances in a
#' Fay-Herriot model should use \code{lin_correction = "leverage"}.
#'
#' The cluster bootstrap resamples PSUs within each domain, and within strata
#' where given. It uses the rescaled bootstrap of Rao and Wu (1988). In a cell
#' with m PSUs, m - 1 PSUs are drawn with replacement and the weights are scaled
#' by m / (m - 1). This makes the bootstrap variance of a mean agree with the
#' linearized variance on average. A threshold function is evaluated again in
#' each replicate. When \code{boot_type = "calibrate"}, each replicate is
#' calibrated to \code{totals}.
#'
#' A domain with a single PSU has no estimate of the between PSU variance. With
#' \code{single_psu = "smooth"}, its variance is its household level variance
#' plus a pooled between PSU variance. The household level variance is
#' \eqn{V_{hh} = n / (n - 1) \sum_i z_i^2}, with \eqn{z_i} as above. In a
#' domain with one PSU it reflects only the variation within that PSU. The
#' within PSU variance \eqn{W_d} is computed in the same way, but each
#' household is centered on the mean of its own PSU, and the factor is
#' \eqn{n / (n - m)}. In a domain with two or more PSUs, \eqn{U_d - W_d} then
#' estimates the between PSU variance per household times
#' \eqn{\sum_c a_c^2}, where \eqn{U_d} is the linearized variance with
#' \code{smooth_correction}. Within each group r of \code{deff_group}, the
#' pooled between PSU variance is
#' \eqn{B_r = \sum_d (U_d - W_d) / \sum_d \sum_c a_c^2}, over the domains
#' with two or more PSUs. A single PSU domain has a share of one, so its
#' variance is \eqn{V_{hh} + B_r}. This does not depend on the size of its
#' PSU. A pool is used only if its domains hold at least
#' \code{smooth_min_psu} PSUs and \eqn{B_r} is positive. Otherwise the next
#' coarser level of \code{deff_group} is used, and finally all domains. If
#' the value over all domains is not positive, it is set to zero with a
#' warning, and single PSU domains get only \eqn{V_{hh}}. The level used is
#' returned in \code{deff}. The design effects
#' \eqn{deff_r = \sum_d U_d / \sum_d V_{hh,d}} and
#' \eqn{deff1_r = \sum_d U_d / \sum_d W_d} are reported for information. For
#' the mean and rates the variances are computed analytically. For other
#' indicators \eqn{U_d} comes from the cluster bootstrap, and \eqn{V_{hh}} and
#' \eqn{W_d} come from household bootstraps within the domain and within the
#' PSU.
#'
#' The variance of a domain with two or three PSUs rests on one or two degrees
#' of freedom. It is unbiased on average across domains but too noisy to use
#' domain by domain. Do not use such variances directly as sampling variances,
#' for example in a Fay-Herriot model. Smooth them first, for example with a
#' generalized variance function or by pooling a design effect across domains.
#' The same applies to the smoothed variances of single PSU domains, which
#' carry the noise of the household level variance.
#'
#' The household level bootstrap (\code{var_method = "bootstrap"}) resamples
#' households from the whole sample and ignores both clustering and strata. With
#' clustered samples it understates the variance, often by a factor close to the
#' design effect.
#' @references
#' Bell, R. M. and McCaffrey, D. F. (2002). Bias Reduction in Standard Errors
#' for Linear Regression with Multi-Stage Samples. Survey Methodology, 28(2),
#' 169-181. \cr \cr
#' Rao, J. N. K. and Wu, C. F. J. (1988). Resampling Inference with Complex
#' Survey Data. Journal of the American Statistical Association, 83(401),
#' 231-241. \cr \cr
#' Alfons, A. and Templ, M. (2013). Estimation of Social Exclusion Indicators
#' from Complex Surveys: The \R Package \pkg{laeken}. Journal of
#' Statistical Software, 54(15), 1-25.  \cr \cr
#' Social Protection Committee (2001). Report on Indicators in the Field of
#' Poverty and Social Exclusions, Technical Report, European Union.
#' @seealso \code{\link{povmapObject}}, \code{\link[nlme]{lme}},
#' \code{\link{estimators.povmap}}, \code{\link{povmap_summaries}}
#' @examples
#' \donttest{
#' # Loading sample data
#' data("eusilcA_smp")
#'
#' # Example 1: With weights and naive bootstrap
#' emdi_direct <- direct(y = "eqIncome", smp_data = eusilcA_smp,
#' smp_domains = "district", weights = "weight", threshold = 11064.82, var = TRUE,
#' boot_type = "naive", B = 50, seed = 123, X_calib = NULL, totals = NULL,
#' na.rm = TRUE)
#'
#' # Example 2: With function as threshold
#' emdi_direct <- direct(y = "eqIncome", smp_data = eusilcA_smp,
#' smp_domains = "district", weights = "weight", threshold =
#' function(y, weights){0.6 * wtd.quantile(y, weights, 0.5)}, na.rm = TRUE)
#'
#' # Example 3: With custom indicators
#' emdi_direct <- direct(y = "eqIncome", smp_data = eusilcA_smp,
#' smp_domains = "district", weights = "weight", threshold = 10859.24,
#' var = TRUE, boot_type = "naive", B = 50, seed = 123, X_calib = NULL,
#' totals = NULL, custom_indicator = list(my_max = function(y, weights,
#' threshold){max(y)}, my_min = function(y, weights, threshold){min(y)}),
#' na.rm = TRUE)
#'
#' # Example 4: Clustered sample with the linearized variance. The data have no
#' # PSU variable, so groups of households are used as PSUs for illustration.
#' eusilcA_smp$psu <- ave(seq_len(nrow(eusilcA_smp)), eusilcA_smp$district,
#' FUN = function(i) ceiling(seq_along(i) / 5))
#' eusilcA_smp$psu <- paste(eusilcA_smp$district, eusilcA_smp$psu)
#' emdi_direct <- direct(y = "eqIncome", smp_data = eusilcA_smp,
#' smp_domains = "state", weights = "weight", threshold = 11064.82,
#' var = TRUE, cluster = "psu", B = 20, na.rm = TRUE)
#' }
#' @export
#' @importFrom boot boot
#' @importFrom MASS ginv
#' @importFrom stats aggregate runif weighted.mean
#' @importFrom UPSvarApprox approx_var_est 


direct <- function(y,
                   smp_data,
                   smp_domains,
                   weights = NULL,
                   design = NULL,
                   threshold = NULL,
                   var = FALSE,
                   boot_type = "naive",
                   B = 50,
                   seed = 123,
                   X_calib = NULL,
                   totals = NULL,
                   custom_indicator = NULL,
                   na.rm = FALSE,
                   HT = FALSE,
                   HTmethod = "Simple",
                   cluster = NULL,
                   strata = NULL,
                   var_method = NULL,
                   single_psu = "smooth",
                   deff_group = NULL,
                   lin_correction = "standard",
                   smooth_correction = "leverage",
                   smooth_min_psu = 20){

  smp_data <- as.data.frame(smp_data)

  if (is.null(strata) && !is.null(design)) {
    strata <- design
  }
  if (identical(var_method, "HT")) {
    HT <- TRUE
  }

  direct_check(y = y, smp_data = smp_data, smp_domains = smp_domains,
               weights = weights, design = design, threshold = threshold,
               var = var, boot_type = boot_type,
               B = B, seed = seed, X_calib = X_calib, totals = totals,
               na.rm = na.rm, custom_indicator = custom_indicator,HT=HT,
               cluster = cluster, strata = strata, var_method = var_method,
               single_psu = single_psu, deff_group = deff_group,
               lin_correction = lin_correction,
               smooth_correction = smooth_correction,
               smooth_min_psu = smooth_min_psu)

  var_method <- dir_resolve_var_method(var = var, var_method = var_method,
                                       HT = HT, cluster = cluster)

  # Save call ------------------------------------------------------------------
  call <- match.call()

  # Data manipulation and notational framework ---------------------------------

  # The function framework_dir can be found in script framework_direct.R
  framework <- framework_dir(y = y,
                             smp_data = smp_data,
                             smp_domains = smp_domains,
                             weights = weights,
                             threshold = threshold,
                             custom_indicator = custom_indicator,
                             na.rm = na.rm)

  result_point <- mapply( FUN = point_estim_direct,
                          direct_estimator =  framework$indicator_list,
                          indicator_name =  framework$indicator_names,
                          MoreArgs = list(
                            framework = framework,
                            boot_type = boot_type,
                            B = B,
                            seed = seed,
                            X_calib = X_calib,
                            totals = totals
                          ),
                          SIMPLIFY = F
  )

  warnlist <- character()
  deff_info <- NULL
  if (var_method %in% c("linearized", "cluster_bootstrap")) {
    res <- direct_cluster_wrapper(framework = framework,
                                  result_point = result_point,
                                  cluster = cluster, strata = strata,
                                  var_method = var_method,
                                  single_psu = single_psu,
                                  deff_group = deff_group,
                                  lin_correction = lin_correction,
                                  smooth_correction = smooth_correction,
                                  smooth_min_psu = smooth_min_psu,
                                  boot_type = boot_type, B = B, seed = seed,
                                  X_calib = X_calib, totals = totals)
    deff_info <- res$deff
    res <- res$res
  } else if (var == TRUE) {
    envir <- environment()
    res <- mapply(FUN = direct_variance,
                  direct_estimator =  framework$indicator_list,
                  indicator_name =  framework$indicator_names,
                  indicator = result_point,
                  MoreArgs = list(
                    y = framework$y,
                    weights = framework$weights,
                    smp_data = framework$smp_data,
                    smp_domains = framework$smp_domains_vec,
                    design = design,
                    HT = HT,
                    HTmethod = HTmethod, 
                    bootType = boot_type,
                    B = B,
                    seed = seed,
                    X_calib = X_calib,
                    totals = totals,
                    threshold = framework$threshold,
                    envir = envir
                  ),
                  SIMPLIFY = F
    )
    if (length(warnlist) > 0) {
      warning(paste0("For the following domains at least one bootstrap failed ",
                     ", this may be due to a very small sample size. For these domains ",
                     "the variance estimation is based on a reduced number of ",
                     "bootstrap iteration. To see the number of successful" ,
                     " bootstrap iterations for each domain and indicator, have a look at",
                     " the value successful_bootstraps in the returned object."))
    }
  } else {
    res <- result_point
  }
  ####### Putting together the emdi object


  ind <- cbind(res[[1]]$valueByDomain$Domain,
               as.data.frame(lapply(res, function(erg){erg$valueByDomain[,2]}))
  )
  if (!var) {
    MSE <- NULL
    colnames(ind) <- c("Domain", framework$indicator_names)
  } else {
    MSE <- cbind(res[[1]]$varByDomain$Domain,
                 as.data.frame(lapply(res, function(erg){erg$varByDomain[,2]}))
    )
    colnames(MSE) <- colnames(ind) <- c("Domain", framework$indicator_names)
  }

  if (var_method %in% c("linearized", "cluster_bootstrap")) {
    sucInd <- vapply(res, function(erg) {as.numeric(erg$n_success)},
                     numeric(length(levels(framework$smp_domains_vec))))
    sucInd <- matrix(sucInd,
                     nrow = length(levels(framework$smp_domains_vec)),
                     dimnames = list(levels(framework$smp_domains_vec),
                                     framework$indicator_names))
  } else if (length(warnlist) > 0) {
    failed_BS <- do.call(rbind, lapply(strsplit(warnlist, split = ":_:"), t))
    colnames(failed_BS) <- c("Domain", "Indicator")
    failed_BS <- as.data.frame(failed_BS)
    failed_BS$Domain <- factor(failed_BS$Domain,
                               levels = levels(framework$smp_domains_vec))
    failed_BS$Indicator <- factor(failed_BS$Indicator,
                                  levels = framework$indicator_names)
    sucInd <- B - table(failed_BS$Domain, failed_BS$Indicator)
  }
  else {
    failed_BS <- matrix(data = 0,
                        nrow = length(levels(framework$smp_domains_vec)),
                        ncol = length(framework$indicator_names),
                        dimnames = list(levels(framework$smp_domains_vec),
                                        framework$indicator_names)
    )
    sucInd <- B - failed_BS

  }

  direct_out <- list(
    ind = ind,
    MSE = MSE,
    framework = framework[c("N_dom_smp",
                            "N_smp",
                            "smp_domains",
                            "smp_data",
                            "smp_domains_vec")],
    call = call,
    successful_bootstraps = sucInd,
    var_method = var_method,
    deff = deff_info
  )

  class(direct_out) <- c( "direct", "povmap")
  return(direct_out)
}













# Prepares the design information and the bootstrap multipliers once, and
# applies direct_variance_cluster() to every indicator.
direct_cluster_wrapper <- function(framework, result_point, cluster, strata,
                                   var_method, single_psu, deff_group,
                                   lin_correction = "standard",
                                   smooth_correction = "leverage",
                                   smooth_min_psu = 20, boot_type,
                                   B, seed, X_calib, totals) {
  smp <- framework$smp_data
  domain <- framework$smp_domains_vec
  cluster_vec <- smp[[cluster]]
  strata_vec <- if (is.null(strata)) NULL else smp[[strata]]
  if (anyNA(cluster_vec) || (!is.null(strata_vec) && anyNA(strata_vec))) {
    stop(strwrap(prefix = " ", initial = "",
                 "The cluster and strata variables must not contain missing
                 values in the observations used for estimation."))
  }
  cells <- dir_design_cells(domain = domain, cluster = cluster_vec,
                            strata = strata_vec)
  dom_levels <- levels(domain)
  if (is.null(deff_group)) {
    group <- data.frame(group = rep("all", length(dom_levels)))
  } else {
    group <- data.frame(lapply(stats::setNames(deff_group, deff_group),
                               function(v) {
      g <- tapply(as.character(smp[[v]]), domain, function(x) unique(x))
      if (any(lengths(g) != 1)) {
        stop(strwrap(prefix = " ", initial = "",
                     paste0("deff_group variable ", v, " must be constant
                            within each domain.")))
      }
      unname(unlist(g[dom_levels]))
    }), stringsAsFactors = FALSE, check.names = FALSE)
  }


  n_psu <- cells$n_psu_dom[dom_levels]
  if (any(n_psu < 2)) {
    if (single_psu == "smooth") {
      message(strwrap(prefix = " ", initial = "",
                      paste0(sum(n_psu < 2), " domain(s) have a single PSU.
                      Their variance is the household level variance plus a
                      pooled between PSU variance.")))
    } else {
      message(strwrap(prefix = " ", initial = "",
                      paste0(sum(n_psu < 2), " domain(s) have a single PSU.
                      Their variance is set to NA.")))
    }
  }

  calibrate <- boot_type == "calibrate" && !is.null(framework$weights)
  if (calibrate) {
    X_calib <- as.matrix(X_calib)
    if (is.null(totals)) {
      totals <- apply(X_calib, 2, function(i) sum(i * framework$weights_vec))
    }
  } else {
    X_calib <- NULL
    totals <- NULL
  }

  needs_boot <- var_method == "cluster_bootstrap" ||
    any(vapply(framework$indicator_names, function(nm) {
      is.null(dir_linear_variable(nm, 1, 0))
    }, logical(1)))
  multipliers <- list(psu = NULL, household = NULL, within_psu = NULL)
  if (needs_boot) {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    psu_ids <- unique(cells$psu)
    psu_cell <- cells$cell[match(psu_ids, cells$psu)]
    mult_psu <- dir_rescaled_multipliers(psu_cell, B)
    multipliers$psu <- mult_psu[match(cells$psu, psu_ids), , drop = FALSE]
    if (any(n_psu < 2) && single_psu == "smooth") {
      multipliers$household <- dir_rescaled_multipliers(as.character(domain),
                                                        B)
      multipliers$within_psu <- dir_rescaled_multipliers(cells$psu, B)
    }
  }

  res <- mapply(FUN = direct_variance_cluster,
                direct_estimator = framework$indicator_list,
                indicator_name = framework$indicator_names,
                indicator = unname(result_point),
                MoreArgs = list(y_vec = framework$y_vec,
                                weights_vec = framework$weights_vec,
                                domain = domain,
                                design_cells = cells,
                                var_method = var_method,
                                single_psu = single_psu,
                                deff_group = group,
                                threshold = framework$threshold,
                                multipliers = multipliers,
                                X_calib = X_calib,
                                totals = totals,
                                B = B,
                                lin_correction = lin_correction,
               smooth_correction = smooth_correction,
               smooth_min_psu = smooth_min_psu),
                SIMPLIFY = FALSE)
  names(res) <- framework$indicator_names

  deff <- NULL
  if (any(n_psu < 2) && single_psu == "smooth") {
    deff <- do.call(rbind, lapply(res, function(erg) erg$deff))
    rownames(deff) <- NULL
  }
  list(res = res, deff = deff)
}
