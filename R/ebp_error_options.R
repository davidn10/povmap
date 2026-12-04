## ebp_error_options.R -- error and uncertainty options of ebp() on the GLS path.
##
## Standard EBP and semi-parametric EBP are settings of the same call. With every option at its default nothing in
## this file runs, and ebp() draws exactly the random numbers it drew before, so its results are unchanged.
##
##   household_errors          "normal" or "empirical". Empirical errors are drawn from the GLS residuals, centered
##                              within area and rescaled to Henderson's sigma_e2.
##   area_effects              "normal" or "mixture" (mixture: see ebp_mixture.R, not yet available).
##   draw_coefficients         TRUE draws beta from N(beta hat, gls_vcov) in every Monte Carlo population, and
##                              recomputes the in-sample area effects from the drawn beta.
##   draw_variance_components  not yet available.
##   uncertainty               "bootstrap" (parametric bootstrap, generated under the options above) or
##                              "simulation" (variance of each indicator across the L Monte Carlo populations).

# Argument checks. Returns the resolved options, with active = TRUE when any of them departs from the default path.
ebp_error_options <- function(household_errors = "normal", area_effects = "normal", max_components = 2L,
                              draw_coefficients = NULL, draw_variance_components = FALSE,
                              uncertainty = "bootstrap", weights_type = NULL, L = 50, MSE = FALSE,
                              boot_type = "parametric", smp_subdomains = NULL, pop_subdomains = NULL,
                              MSE_pop_weights = NULL, data.table = FALSE, benchmark = NULL) {
  one_of <- function(x, name, values) {
    if (!(is.character(x) && length(x) == 1L && x %in% values)) {
      stop(name, " must be one of ", paste0("\"", values, "\"", collapse = ", "), ".", call. = FALSE)
    }
  }
  one_of(household_errors, "household_errors", c("normal", "empirical"))
  one_of(area_effects, "area_effects", c("normal", "mixture"))
  one_of(uncertainty, "uncertainty", c("bootstrap", "simulation"))
  if (!(is.numeric(max_components) && length(max_components) == 1L && max_components %in% 1:4)) {
    stop("max_components must be a whole number from 1 to 4.", call. = FALSE)
  }
  if (!(is.logical(draw_variance_components) && length(draw_variance_components) == 1L &&
        !is.na(draw_variance_components))) {
    stop("draw_variance_components must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(draw_coefficients)) draw_coefficients <- identical(uncertainty, "simulation")
  if (!(is.logical(draw_coefficients) && length(draw_coefficients) == 1L && !is.na(draw_coefficients))) {
    stop("draw_coefficients must be TRUE, FALSE or NULL.", call. = FALSE)
  }
  if (identical(area_effects, "mixture")) {
    stop("area_effects = \"mixture\" is not available yet.", call. = FALSE)
  }
  if (isTRUE(draw_variance_components)) {
    stop("draw_variance_components = TRUE is not available yet.", call. = FALSE)
  }

  active <- !identical(household_errors, "normal") || !identical(area_effects, "normal") ||
    isTRUE(draw_coefficients) || isTRUE(draw_variance_components) ||
    (isTRUE(MSE) && identical(uncertainty, "simulation"))

  if (active) {
    where <- "household_errors, area_effects, draw_coefficients and uncertainty = \"simulation\""
    if (!identical(weights_type, "gls")) stop(where, " need weights_type = \"gls\".", call. = FALSE)
    if (L < 1) stop(where, " need Monte Carlo draws, L > 0.", call. = FALSE)
    if (!is.null(smp_subdomains) || !is.null(pop_subdomains)) {
      stop(where, " are available only for the one-fold model.", call. = FALSE)
    }
    if (!is.null(MSE_pop_weights)) stop(where, " cannot be combined with MSE_pop_weights.", call. = FALSE)
    if (isTRUE(data.table)) stop(where, " need data.table = FALSE.", call. = FALSE)
  }
  if (isTRUE(MSE) && identical(uncertainty, "simulation")) {
    if (L < 2) stop("uncertainty = \"simulation\" needs L of at least 2.", call. = FALSE)
    if (!is.null(benchmark)) {
      stop("uncertainty = \"simulation\" cannot be combined with benchmark.", call. = FALSE)
    }
    if (!isTRUE(draw_coefficients)) {
      warning("uncertainty = \"simulation\" without draw_coefficients measures no parameter uncertainty, ",
              "so the MSE is understated.", call. = FALSE)
    }
  }
  list(household_errors = household_errors, area_effects = area_effects,
       max_components = as.integer(max_components), draw_coefficients = draw_coefficients,
       draw_variance_components = draw_variance_components, uncertainty = uncertainty, active = active)
}

ebp_opts_active <- function(framework) isTRUE(framework$ebp_opts$active)

# Everything the options need from the sample, computed once per fit. Stored in model_par$ebp_aux.
#   pool    household residuals y - X beta, centered within area by the weighted area mean, rescaled so their
#           weighted variance is sigma_e2. Every weighted area mean of the pool is zero.
#   y, X, w, idx, gamma, vcov_chol   what a coefficient draw needs to recompute the in-sample area effects.
ebp_opts_aux <- function(framework, fixed, transformation_par, model_par) {
  d <- transformation_par$transformed_data
  y <- d[[all.vars(fixed)[1]]]
  X <- model.matrix(fixed, d)
  w <- if (is.null(framework$weights)) rep(1, length(y)) else d[[framework$weights]]
  area <- as.character(framework$smp_domains_vec)
  idx <- split(seq_along(area), factor(area, levels = unique(area)))
  aux <- list(y = y, X = X, w = w, idx = idx, gamma = model_par$gls_gamma)

  if (identical(framework$ebp_opts$household_errors, "empirical")) {
    res <- as.numeric(y - X %*% model_par$betas)
    pool <- numeric(length(res))
    for (ix in idx) pool[ix] <- res[ix] - sum(w[ix] * res[ix]) / sum(w[ix])
    v <- sum(w * pool^2) / sum(w)
    if (!(v > 0)) stop("household_errors = \"empirical\": the within-area residuals are all zero.", call. = FALSE)
    aux$pool <- pool * sqrt(model_par$sigmae2est / v)
  }
  if (isTRUE(framework$ebp_opts$draw_coefficients)) {
    V <- model_par$gls_vcov
    R <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(R)) {
      ## Not positive definite to machine precision: use the symmetric square root of its non-negative part.
      ev <- eigen((V + t(V)) / 2, symmetric = TRUE)
      R <- t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), length(ev$values)))
    }
    aux$vcov_chol <- R
  }
  aux
}

# One coefficient draw. Returns gen_model with beta, the in-sample area effects and mu recomputed from the draw.
# The variance components, gamma and sigmav2est are unchanged.
ebp_draw_coefficients <- function(framework, model_par, gen_model, fixed) {
  aux <- model_par$ebp_aux
  R <- aux$vcov_chol
  beta <- as.numeric(model_par$betas) + as.numeric(crossprod(R, rnorm(ncol(R))))
  res <- as.numeric(aux$y - aux$X %*% beta)
  re_smp <- vapply(seq_along(aux$idx), function(i) {
    ix <- aux$idx[[i]]
    aux$gamma[i] * sum(aux$w[ix] * res[ix]) / sum(aux$w[ix])
  }, numeric(1))
  re_full <- numeric(length(framework$dist_obs_dom))
  re_full[framework$dist_obs_dom] <- re_smp
  X_pop <- framework$X_pop_cache
  if (is.null(X_pop)) {
    ## Built as gen_model() builds it when the cache is off.
    pd <- framework$pop_data
    pd[[paste0(fixed[2])]] <- seq_len(nrow(pd))
    X_pop <- model.matrix(fixed, pd)
  }
  gen_model$betas <- beta
  gen_model$rand_eff <- re_full
  gen_model$mu_fixed <- X_pop %*% beta
  gen_model$mu <- gen_model$mu_fixed + rep(re_full, framework$n_pop)
  gen_model
}

# Household errors and area effects of one Monte Carlo population under the options. The random numbers are drawn
# in the order errors_gen() draws them: household errors, then out-of-sample areas, then in-sample areas.
errors_gen_opts <- function(framework, model_par, gen_model) {
  epsilon <- if (identical(framework$ebp_opts$household_errors, "empirical")) {
    pool <- model_par$ebp_aux$pool
    pool[sample.int(length(pool), framework$N_pop, replace = TRUE)]
  } else {
    rnorm(framework$N_pop, 0, sqrt(model_par$sigmae2est))
  }
  vu <- vector(length = framework$N_pop)
  vu[!framework$obs_dom] <- rep(rnorm(framework$N_dom_unobs, 0, sqrt(model_par$sigmau2est)),
                                framework$n_pop[!framework$dist_obs_dom])
  vu[framework$obs_dom] <- rep(rnorm(rep(1, framework$N_dom_smp), 0, sqrt(gen_model$sigmav2est)),
                               framework$n_pop[framework$dist_obs_dom])
  list(epsilon = epsilon, vu = vu, eta = NULL)
}

# Household errors for a bootstrap superpopulation or bootstrap sample of size n, under the options.
ebp_unit_errors <- function(framework, model_par, n) {
  if (identical(framework$ebp_opts$household_errors, "empirical")) {
    pool <- model_par$ebp_aux$pool
    pool[sample.int(length(pool), n, replace = TRUE)]
  } else {
    rnorm(n, 0, sqrt(model_par$sigmae2est))
  }
}
