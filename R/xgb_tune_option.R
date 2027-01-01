# Internal: xgb(tune = TRUE), and the message xgb() gives when its hyperparameters are left at their defaults.
#
# Both are opt-in or silent for the results. Without tune = TRUE nothing here changes an estimate or uses a random number.
# With tune = TRUE the search runs just before xgb() sets its seed for the point fit, so the estimates are exactly those
# of a call that is given the chosen values.

## the arguments of xgb_tune() that xgb() fills in from its own call
.xgb_tune_reserved <- c("fixed", "smp_data", "smp_weights", "domains", "transformation", "rescale_weights", "variance_y")
.xgb_tune_transformations <- c("no", "log", "arcsin", "poisson")

## Which of xgb()'s hyperparameters a call sets, by argument or through `...` under xgboost's other names.
.xgb_hp_given <- function(call_names) {
  intersect(c(names(.xgb_xgb_defaults()), "learning_rate", "min_split_loss", "reg_lambda", "reg_alpha"), call_names)
}

## Checks tune and tune_args before any fit.
.xgb_check_tune <- function(tune, tune_args, hp_given, configs, pool_tune, gb, transformation, tune_rule = "best", bootstrap = FALSE) {
  if (!is.logical(tune) || length(tune) != 1L || is.na(tune)) stop("tune must be TRUE or FALSE.", call. = FALSE)
  if (!is.list(tune_args)) stop("tune_args must be a list of arguments of xgb_tune().", call. = FALSE)
  if (!tune) {
    if (length(tune_args)) stop("tune_args is used only with tune = TRUE.", call. = FALSE)
    if (tune_rule != "best") stop("tune_rule is used only with tune = TRUE.", call. = FALSE)
    return(invisible(NULL))
  }
  bad <- function(...) stop("tune = TRUE ", ..., call. = FALSE)
  if (length(hp_given))
    bad("chooses the hyperparameters, so leave them out of the call (given: ", paste(hp_given, collapse = ", "),
        "). To fix or limit one, give its candidate values in tune_args.")
  if (!is.null(configs)) bad("chooses one configuration, so it can't be used with configs.")
  if (!is.null(pool_tune)) bad("runs its own search, so it can't be used with pool_tune.")
  if (gb$engine != "xgboost") bad("needs gbm_engine = \"xgboost\", because xgb_tune() fits xgboost.")
  if (!is.null(gb$early_stopping_rounds)) bad("chooses the number of rounds, so leave early_stopping_rounds NULL.")
  if (!transformation %in% .xgb_tune_transformations)
    bad("supports transformation ", paste(.xgb_tune_transformations, collapse = ", "), ", as xgb_tune() does.")
  if (tune_rule == "reference") {
    if (!identical(bootstrap, FALSE))
      stop("tune_rule = \"reference\" gives point estimates only so far, so set bootstrap = FALSE.", call. = FALSE)
    if (identical(tune_args$keep_candidates, FALSE) || ("reference" %in% names(tune_args) && is.null(tune_args$reference)) ||
        identical(tune_args$score_scale, "training"))
      stop("tune_rule = \"reference\" needs a reference, keep_candidates = TRUE and a score by area in tune_args.", call. = FALSE)
  }
  if (length(tune_args)) {
    nms <- names(tune_args)
    if (is.null(nms) || any(!nzchar(nms)) || anyDuplicated(nms)) stop("Every element of tune_args needs its own name.", call. = FALSE)
    taken <- intersect(nms, .xgb_tune_reserved)
    if (length(taken))
      stop("xgb() sets ", paste(taken, collapse = ", "), " for the search, so leave it out of tune_args.", call. = FALSE)
    unknown <- setdiff(nms, setdiff(names(formals(xgb_tune)), "..."))
    if (length(unknown))
      stop("tune_args has names that are not arguments of xgb_tune(): ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  invisible(NULL)
}

## The search of tune = TRUE: 50 random settings, with the weak ones dropped after 1, 2 and 5 folds. It applies unless
## tune_args names the search, a grid or values of a hyperparameter, which then make the search as in xgb_tune().
## tune_rule = "reference" adds the default hyperparameters as a candidate, even folds and areas weighted by sample size.
.xgb_tune_search <- function(tune_args, tune_rule = "best") {
  if (tune_rule == "reference") {
    shared <- list(even_folds = TRUE, area_weights = "sample_size", reference = "default")
    tune_args <- c(tune_args, shared[setdiff(names(shared), names(tune_args))])
  }
  if (any(c("search", "grid", .xgb_hp_names) %in% names(tune_args))) return(tune_args)
  wide <- list(search = "random", n_iter = 50, cuts = .XGB_TUNE_CUTS)
  ## the options that need every candidate on every fold
  if (isTRUE(tune_args$keep_oof) || isTRUE(tune_args$overfit_ratio)) wide$cuts <- NULL
  c(tune_args, wide[setdiff(names(wide), names(tune_args))])
}
.XGB_TUNE_CUTS <- c("1" = 0.66, "2" = 0.4, "5" = 0.2)

## Runs the search on the estimation sample and returns the xgb_tune() result.
.xgb_run_tune <- function(tune_args, fixed, smp_data, smp_weights, domains, transformation, rescale_weights, variance_y,
                          seed, cpus, dots, tune_rule = "best") {
  tune_args <- .xgb_tune_search(tune_args, tune_rule)
  args <- list(fixed = fixed, smp_data = as.data.frame(smp_data), smp_weights = smp_weights, domains = domains,
               transformation = transformation, rescale_weights = rescale_weights, variance_y = variance_y)
  if (!"seed" %in% names(tune_args)) args["seed"] <- list(seed)
  if (!"cpus" %in% names(tune_args)) args$cpus <- cpus
  if (!"nthread" %in% names(dots)) dots$nthread <- 1   # as in xgb()'s own fits
  ## xgb_tune() leaves its stopped cluster registered with foreach
  on.exit(foreach::registerDoSEQ(), add = TRUE)
  do.call(xgb_tune, c(args, tune_args, dots))
}

## The message of a call that leaves some or all hyperparameters out.
.xgb_untuned_message <- function(gb, transformation, given = character(0)) {
  if (!isTRUE(getOption("povmap.xgb_untuned_message", TRUE))) return(invisible(NULL))
  if (length(given)) {
    if (gb$engine != "xgboost") return(invisible(NULL))
    alias <- c(learning_rate = "eta", min_split_loss = "gamma", reg_lambda = "lambda", reg_alpha = "alpha")
    named <- ifelse(given %in% names(alias), alias[given], given)
    d <- .xgb_xgb_defaults()
    d <- d[setdiff(names(d), named)]
    if (length(d))
      message("xgb(): the call names some hyperparameters. The others are ", paste(names(d), unlist(d), sep = " = ", collapse = ", "),
              ". A call that names none uses a different set, see the section on default hyperparameters in ?xgb. ",
              "options(povmap.xgb_untuned_message = FALSE) turns this message off.")
    return(invisible(NULL))
  }
  how <- if (gb$engine != "xgboost") {
    "xgb_tune() fits xgboost only, so values for this engine have to be chosen another way."
  } else if (!transformation %in% .xgb_tune_transformations) {
    paste0("xgb_tune() does not support transformation = \"", transformation, "\", so they have to be chosen another way.")
  } else if (!is.null(gb$early_stopping_rounds)) {
    "For final results, consider a wide search by cross-validation with xgb_tune(search = \"random\")."
  } else {
    "For final results, consider tune = TRUE, a wide search by cross-validation."
  }
  message("xgb(): the hyperparameters are the package defaults and were not tuned to this sample. ", how,
          " options(povmap.xgb_untuned_message = FALSE) turns this message off.")
}
