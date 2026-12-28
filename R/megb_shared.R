# Internal: a part of the bootstrap's area effects that the areas of a group share, megb(boot_shared_group = ). NULL, the default, changes nothing.
#
# The bootstrap draws the area effects independently. Real errors are partly shared within larger groups, such as states:
# a model that is off for one area of a state tends to be off for the others too. Independent draws then make the error of
# a state average too small and the differences within a state too large. Benchmarking to state targets removes most of the
# shared error, so the MSE of the benchmarked estimates comes out too large.
#
# boot_shared_group = "state" names a column of pop_data that groups the areas. Several columns can be given
# if they are nested, such as c("state", "lga") for wards. With boot_var_model = "predicted" the area effects are then
#   u_d = q_d (sqrt(1 - sum_k p_k) u0_d + sum_k sqrt(p_k) sigma z_k,g(d)),
# where u0_d is today's draw, sigma^2 the variance of the pool it is drawn from, q_d the factor of the predicted variance model
# and z standard normal, one per group. The total variance of an area effect does not change, only how much of it is shared.
#
# The shared variances tau_k are estimated by a plain REML fit to the booster residuals (out-of-fold where the fit kept them),
#   r_j = mu + sum_k v_k,g(d) + u_d + a_j + noise_j,
# with one variance for all areas, one for all EAs and the mean noise variance, and p_k = tau_k / (sum_k tau_k + sigma_u^2).
# 1.0.8.9055 let the variances of this fit follow the predicted level, as those of the draws do. Its totals were unstable. Where
# the true variances do not follow the level closely they were between half and 2.4 times the truth, and the share moved with them.

# The groups of each domain: a list of named vectors, innermost column first. NULL when no column is named.
.megb_shared_groups <- function(pop_data, dom_name, cols) {
  if (is.null(cols)) return(NULL)
  if (!is.null(getOption("povmap.boot_area_var.district_cap")) || !is.null(getOption("povmap.boot_area_var.district")))
    stop("boot_shared_group and options(povmap.boot_area_var.district_cap) or (povmap.boot_area_var.district) both draw a shared part. Use only boot_shared_group.", call. = FALSE)
  if (!is.character(cols) || !length(cols) || anyNA(cols) || anyDuplicated(cols) || !all(cols %in% colnames(pop_data)))
    stop("boot_shared_group must name columns of pop_data.", call. = FALSE)
  dom <- as.character(pop_data[[dom_name]]); first <- !duplicated(dom)
  out <- lapply(cols, function(k) {
    g <- as.character(pop_data[[k]])
    if (anyNA(g)) stop("boot_shared_group: column '", k, "' has missing values.", call. = FALSE)
    if (any(g != g[first][match(dom, dom[first])]))
      stop("boot_shared_group: some areas lie in more than one group of '", k, "'.", call. = FALSE)
    stats::setNames(g[first], dom[first])
  })
  names(out) <- cols
  out <- out[order(-vapply(out, function(g) length(unique(g)), 0L))]
  for (k in seq_along(out)[-1])
    if (any(rowSums(table(out[[k - 1L]], out[[k]]) > 0) > 1))
      stop("boot_shared_group: the groups of '", names(out)[k - 1L], "' are not nested in those of '",
           names(out)[k], "'.", call. = FALSE)
  out
}

# REML of the shared variances tau (one per level of `groups`, innermost first), sigma_u^2 and sigma_a^2. r: residuals; smp_dom:
# domain index of each row; groups: list of group labels per domain; noise: noise variance per row, of which the mean is used.
# The levels are integrated out one after the other, from the areas outwards, with three sums per group.
.megb_shared_reml <- function(r, smp_dom, groups, noise) {
  du <- sort(unique(smp_dom)); f <- match(smp_dom, du); K <- length(groups)
  at <- du; maps <- vector("list", K)            # maps[[k]]: the group of each unit of the level below
  for (k in seq_len(K)) {
    g <- groups[[k]][at]; u <- unique(g); maps[[k]] <- match(g, u); at <- at[match(u, g)]
  }
  vr <- stats::var(r); noise <- mean(noise); n <- length(r)
  none <- list(tau = rep(0, K), sigma_u2 = 0, sigma_a2 = 0, convergence = 0L)
  if (!is.finite(vr) || vr <= 0) return(none)
  nll <- function(p) {
    tau <- p[seq_len(K + 1L)] * vr; v <- p[K + 2L] * vr + noise
    S  <- T1 <- as.numeric(table(f)) / v; Tr <- as.numeric(rowsum(r, f)) / v
    q11 <- n / v; q1r <- sum(r) / v; qrr <- sum(r^2) / v; ld <- n * log(v)
    for (k in 0:K) {
      if (k > 0L) { Z <- rowsum(cbind(S, T1, Tr), maps[[k]]); S <- Z[, 1]; T1 <- Z[, 2]; Tr <- Z[, 3] }
      d <- 1 + tau[k + 1L] * S; cc <- tau[k + 1L] / d
      q11 <- q11 - sum(cc * T1^2); q1r <- q1r - sum(cc * T1 * Tr); qrr <- qrr - sum(cc * Tr^2); ld <- ld + sum(log(d))
      S <- S / d; T1 <- T1 / d; Tr <- Tr / d
    }
    0.5 * (ld + log(q11) + qrr - q1r^2 / q11)
  }
  fits <- lapply(c(0.02, 0.2), function(s) stats::optim(c(0.15, rep(s, K), 0.2), nll, method = "L-BFGS-B",
                                                       lower = c(rep(0, K + 1L), 1e-8), upper = rep(10, K + 2L)))
  opt <- fits[[which.min(vapply(fits, `[[`, 0, "value"))]]
  list(tau = opt$par[1L + seq_len(K)] * vr, sigma_u2 = opt$par[1L] * vr, sigma_a2 = opt$par[K + 2L] * vr,
       convergence = opt$convergence)
}

# The shares p_k of the area variance, from the REML fit.
.megb_shared_shares <- function(fit) {
  total <- sum(fit$tau) + fit$sigma_u2
  if (total > 0) fit$tau / total else 0 * fit$tau
}

# u0: today's draws (domains by B, before the factor q). Returns the draws with the shared part, also before the factor. The
# normal draws have their own stream (seed + 4000037), so no other random number changes.
.megb_shared_draw <- function(u0, groups, share, ran_var, seed) {
  if (!any(share > 0) || !(ran_var > 0)) return(u0)
  .megb_keep_rng({
    set.seed((if (is.null(seed)) 1L else as.integer(seed)) + 4000037L)
    out <- sqrt(max(0, 1 - sum(share))) * u0
    for (k in seq_along(groups)) {
      lab <- sort(unique(groups[[k]]))
      z <- matrix(stats::rnorm(length(lab) * ncol(u0)), nrow = length(lab))
      out <- out + sqrt(share[k] * ran_var) * z[match(groups[[k]], lab), , drop = FALSE]
    }
    out
  })
}
