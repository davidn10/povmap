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
.xgb_check_tune <- function(tune, tune_args, hp_given, configs, pool_tune, gb, transformation) {
  if (!is.logical(tune) || length(tune) != 1L || is.na(tune)) stop("tune must be TRUE or FALSE.", call. = FALSE)
  if (!is.list(tune_args)) stop("tune_args must be a list of arguments of xgb_tune().", call. = FALSE)
  if (!tune) {
    if (length(tune_args)) stop("tune_args is used only with tune = TRUE.", call. = FALSE)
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
  if (length(tune_args)) {
    nms <- names(tune_args)
    if (is.null(nms) || any(!nzchar(nms)) || anyDuplicated(nms)) stop("Every element of tune_args needs its own name.", call. = FALSE)
    taken <- intersect(nms, .xgb_tune_reserved)
    if (length(taken))
      stop("xgb() sets ", paste(taken, collapse = ", "), " for the search, so leave it out of tune_args.", call. = FALSE)
    unknown <- setdiff(nms, setdiff(names(formals(xgb_tune)), "..."))
    if (length(unknown))
      stop("tune_args has names that are not arguments of xgb_tune(): ", paste(unknown, collapse = ", "), ".", call. = FALSE)
    ## the search fits every candidate with colsample_bynode = 1, whatever value the candidate has
    if ("colsample_bynode" %in% c(nms, names(tune_args$grid), names(tune_args$bounds)))
      stop("xgb_tune() does not vary colsample_bynode in its fits, so leave it out of tune_args.", call. = FALSE)
  }
  invisible(NULL)
}

## Runs the search on the estimation sample and returns the xgb_tune() result.
.xgb_run_tune <- function(tune_args, fixed, smp_data, smp_weights, domains, transformation, rescale_weights, variance_y,
                          seed, cpus, dots) {
  args <- list(fixed = fixed, smp_data = as.data.frame(smp_data), smp_weights = smp_weights, domains = domains,
               transformation = transformation, rescale_weights = rescale_weights, variance_y = variance_y)
  if (!"seed" %in% names(tune_args)) args["seed"] <- list(seed)
  if (!"cpus" %in% names(tune_args)) args$cpus <- cpus
  if (!"nthread" %in% names(dots)) dots$nthread <- 1   # as in xgb()'s own fits
  ## xgb_tune() leaves its stopped cluster registered with foreach
  on.exit(foreach::registerDoSEQ(), add = TRUE)
  do.call(xgb_tune, c(args, tune_args, dots))
}

## The message of a call that leaves every hyperparameter at its default.
.xgb_untuned_message <- function(gb, transformation) {
  if (!isTRUE(getOption("povmap.xgb_untuned_message", TRUE))) return(invisible(NULL))
  how <- if (gb$engine != "xgboost") {
    "xgb_tune() fits xgboost only, so values for this engine have to be chosen another way."
  } else if (!transformation %in% .xgb_tune_transformations) {
    paste0("xgb_tune() does not support transformation = \"", transformation, "\", so they have to be chosen another way.")
  } else if (!is.null(gb$early_stopping_rounds)) {
    "xgb_tune() chooses them by cross-validation."
  } else {
    "tune = TRUE, or xgb_tune(), chooses them by cross-validation."
  }
  message("xgb(): the hyperparameters are the package defaults and were not tuned to this sample. ", how,
          " options(povmap.xgb_untuned_message = FALSE) turns this message off.")
}
