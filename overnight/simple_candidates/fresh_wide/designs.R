# Made-up test designs, written out so that the script needs no other file
gen_syn <- function (seed, nd = 80, ns = 20, nsd = 60, per = 8) 
{
    set.seed(seed)
    pop <- expand.grid(sa = seq_len(ns), dom = seq_len(nd))
    pop$sub <- sprintf("%03d_%02d", pop$dom, pop$sa)
    pop$reg <- sprintf("r%d", (pop$dom - 1)%/%20 + 1)
    for (k in 1:5) pop[[paste0("x", k)]] <- rnorm(nrow(pop)) + rnorm(nd, 0, 0.5)[pop$dom]
    u <- rnorm(nd, 0, 0.3)[pop$dom]
    pop$npop <- round(runif(nrow(pop), 50, 500))
    pop$p <- plogis(-1 + 0.8 * pop$x1 + 0.6 * sin(2 * pop$x2) + 0.5 * pop$x3 * (pop$x4 > 0) + u + rnorm(nrow(pop), 0, 0.3))
    pop$dom <- sprintf("%03d", pop$dom)
    sd_ <- sort(sample(unique(pop$dom), nsd))
    smp <- do.call(rbind, lapply(sd_, function(d) {
        s <- pop[pop$dom == d, ][sample(ns, per), ]
        s$y <- rbinom(nrow(s), 20, s$p)/20
        s$wt <- exp(rnorm(nrow(s), 0, 0.4)) * 100
        s
    }))
    truth <- tapply(pop$p * pop$npop, pop$dom, sum)/tapply(pop$npop, pop$dom, sum)
    list(pop = pop, smp = smp, truth = truth, sampled = sd_)
} 
gen_ea <- function (seed, scen = "homo", nd = 150, su = sqrt(0.03), sa = sqrt(0.1), s2 = 0.08) 
{
    nk <- if (grepl("noise3", scen)) 
        3
    else 1
    nm <- if (grepl("small", scen)) 
        12
    else 40
    set.seed(seed)
    Nd <- pmin(pmax(round(exp(rnorm(nd, log(nm), 0.7))), 5), 300)
    dom <- rep(seq_len(nd), Nd)
    pop <- data.frame(dom = sprintf("%03d", dom), ea = sprintf("%03d_%03d", dom, sequence(Nd)))
    for (k in 1:4) pop[[paste0("x", k)]] <- rnorm(nrow(pop)) + rnorm(nd, 0, 0.5)[dom]
    pop$urban <- as.numeric(pop$x1 + rnorm(nrow(pop), 0, 0.5) > 1)
    pop$npop <- round(runif(nrow(pop), 50, 400) * (1 + pop$urban))
    sz <- (log(Nd) - mean(log(Nd)))/sd(log(Nd))
    u <- rnorm(nd) * su * (if (scen == "hetu") 
        exp(0.6 * sz)/sqrt(mean(exp(1.2 * sz)))
    else 1)
    f <- if (scen == "easy") 
        1 + (pop$x1 > 0) + 0.5 * (pop$x2 > 0)
    else 1 + pop$x1 + 0.5 * sin(2 * pop$x2) + 0.4 * pop$x3 * (pop$x4 > 0)
    if (scen == "sub") {
        v <- rnorm(nd, 0, 0.35)
        f <- f + v[dom] * (pop$urban - 0.3)
    }
    if (scen == "clus") {
        ward <- (sequence(Nd) - 1)%/%8
        wk <- paste(dom, ward)
        we <- rnorm(length(unique(wk)), 0, 0.25)
        pop$ward <- wk
        a <- rnorm(nrow(pop), 0, sqrt(sa^2 - 0.25^2)) + we[match(wk, unique(wk))]
    }
    else a <- rnorm(nrow(pop), 0, sa)
    pop$mu <- f + u[dom] + a
    sd_ <- sample(nd, round(0.65 * nd), prob = Nd)
    smp <- do.call(rbind, lapply(sd_, function(d) {
        rows <- which(dom == d)
        n <- min(length(rows), 1 + rpois(1, Nd[d]/(30 * nm/40)))
        pick <- if (scen == "clus") {
            ws <- unique(pop$ward[rows])
            w1 <- ws[sample.int(length(ws), 1)]
            r1 <- rows[pop$ward[rows] == w1]
            if (length(r1) >= n) 
                r1[sample.int(length(r1), n)]
            else c(r1, sample(setdiff(rows, r1), n - length(r1)))
        }
        else rows[sample.int(length(rows), n, prob = pop$npop[rows])]
        s <- pop[pick, ]
        s$y <- s$mu + rnorm(n, 0, sqrt(nk * s2))
        s$s2 <- s2
        s$w <- 1
        s
    }))
    truth <- tapply(pop$mu * pop$npop, pop$dom, sum)/tapply(pop$npop, pop$dom, sum)
    nsm <- table(factor(smp$dom, levels = names(truth)))
    list(pop = pop, smp = smp, truth = truth, nsmp = setNames(as.integer(nsm), names(nsm)))
} 
make <- function (design, seed) 
{
    if (design == "syn") {
        d <- gen_syn(seed)
        return(c(d, list(fx = y ~ x1 + x2 + x3 + x4 + x5, unit = 100, call = list(smp_weights = "wt", pop_weights = "npop", domains = "dom", sub_domains = "sub", 
            transformation = "arcsin", L = 20))))
    }
    if (design %in% c("eus_pov", "eus_inc")) {
        data("eusilcA_pop", package = "povmap", envir = environment())
        pop <- eusilcA_pop
        pop$uid <- seq_len(nrow(pop))
        pop$dom <- as.character(pop$district)
        pop$npop <- 1
        pop$y <- if (design == "eus_pov") 
            as.numeric(pop$eqIncome < 0.6 * median(pop$eqIncome))
        else pop$eqIncome/1000
        set.seed(seed)
        doms <- unique(pop$dom)
        sd_ <- sample(doms, 70)
        smp <- do.call(rbind, lapply(sd_, function(d) {
            i <- which(pop$dom == d)
            pop[i[sample.int(length(i), min(length(i), 12))], ]
        }))
        smp$wt <- 1
        return(list(pop = pop, smp = smp, truth = tapply(pop$y, pop$dom, mean), sampled = sd_, unit = if (design == "eus_pov") 100 else 100/mean(pop$y), 
            fx = y ~ eqsize + cash + self_empl + unempl_ben + age_ben + surv_ben + sick_ben + dis_ben + rent + fam_allow + house_allow + cap_inv + tax_adj, 
            call = list(smp_weights = "wt", pop_weights = "npop", domains = "dom", sub_domains = "uid", transformation = if (design == "eus_pov") "arcsin" else "no", 
                L = 20)))
    }
    d <- gen_ea(seed, "homo")
    vars <- c(paste0("x", 1:4), "urban")
    if (design == "ea_wide") {
        set.seed(seed + 9e+05)
        n <- nrow(d$pop)
        Z <- matrix(rnorm(n * 40), n)
        for (k in 1:20) Z[, k] <- Z[, k] * 0.7 + d$pop[[vars[(k - 1)%%4 + 1]]] * 0.7
        for (k in 31:40) Z[, k] <- rnorm(length(unique(d$pop$dom)))[as.integer(d$pop$dom)]
        colnames(Z) <- zn <- paste0("z", 1:40)
        d$pop <- cbind(d$pop, Z)
        d$smp <- cbind(d$smp, Z[match(d$smp$ea, d$pop$ea), ])
        vars <- c(vars, zn)
    }
    c(d[c("pop", "smp", "truth")], list(sampled = names(d$nsmp)[d$nsmp > 0], unit = 100, fx = reformulate(vars, "y"), call = list(smp_weights = "w", pop_weights = "npop", 
        domains = "dom", sub_domains = "ea", transformation = "no", L = 20)))
} 
mk <- function (seed, weak, red = 0.5, K = 60) 
{
    d <- if (weak) 
        gen_ea(seed, "homo", su = 0.5, sa = 1.5, s2 = 0.8)
    else gen_ea(seed, "homo")
    n <- nrow(d$pop)
    set.seed(seed + 5e+05)
    dr <- scale(as.matrix(d$pop[paste0("x", 1:4)]))
    Z <- sapply(1:K, function(k) sqrt(red) * dr[, (k - 1)%%4 + 1] + sqrt(1 - red) * rnorm(n))
    colnames(Z) <- paste0("z", 1:K)
    d$pop <- cbind(d$pop, Z)
    d$smp <- cbind(d$smp, Z[match(d$smp$ea, d$pop$ea), ])
    c(d[c("pop", "smp", "truth")], list(sampled = names(d$nsmp)[d$nsmp > 0], unit = 100, fx = reformulate(colnames(Z), "y"), call = list(smp_weights = "w", 
        pop_weights = "npop", domains = "dom", sub_domains = "ea", transformation = "no", L = 20)))
} 
mkd <- function (g, s) 
switch(g, many = mk(s, FALSE), weak = mk(s, TRUE), make(g, s)) 
q <- function (e) 
{
    utils::capture.output(r <- suppressWarnings(suppressMessages(e)))
    r
} 

# Rare events in many small areas, 46 related covariates and noisy sub-area rates
gen_col <- function (seed, nd = 300, ns = 200, m = 7, Nsub = 20, per = 40, mu = -2.9, sig = 0.5, su = 0.35, sa = 0.5, K = 46, nf = 8, idio = 0.6, arcsin = FALSE) 
{
    set.seed(seed)
    dom <- rep(seq_len(nd), each = Nsub)
    n <- length(dom)
    F <- matrix(rnorm(nd * nf), nd)[dom, ] * 0.8 + matrix(rnorm(n * nf), n) * 0.6
    set.seed(77)
    B <- matrix(rnorm(nf * K), nf) * matrix(runif(nf * K) < 0.4, nf)
    b <- rnorm(nf)
    b <- b/sqrt(sum(b^2))
    set.seed(seed + 1e+05)
    X <- F %*% B
    X <- scale(X) * sqrt(1 - idio^2) + matrix(rnorm(n * K), n) * idio
    X[, 1:(K/2)] <- pnorm(X[, 1:(K/2)])
    colnames(X) <- paste0("x", 1:K)
    eta <- mu + sig * (drop(F %*% b) + 0.3 * F[, 1] * F[, 2]) + rnorm(nd, 0, su)[dom] + rnorm(n, 0, sa)
    p <- plogis(eta)
    pop <- data.frame(dom = sprintf("%03d", dom), sub = sprintf("%03d_%02d", dom, sequence(rep(Nsub, nd))), npop = round(runif(n, 100, 900)), X)
    truth <- tapply(p * pop$npop, pop$dom, sum)/tapply(pop$npop, pop$dom, sum)
    sd_ <- sort(sample(nd, ns))
    smp <- do.call(rbind, lapply(sd_, function(d) {
        i <- which(dom == d)
        k <- min(Nsub, 1 + rpois(1, m - 1))
        pick <- sample(i, k)
        s <- pop[pick, ]
        nn <- pmax(5, rpois(k, per))
        s$y <- rbinom(k, nn, p[pick])/nn
        s$w <- pop$npop[pick] * Nsub/k
        s
    }))
    list(pop = pop, smp = smp, truth = truth, sampled = sprintf("%03d", sd_), unit = 100, fx = reformulate(colnames(X), "y"), call = list(smp_weights = "w", 
        pop_weights = "npop", domains = "dom", sub_domains = "sub", transformation = if (arcsin) "arcsin" else "no", L = 20))
} 
L3 <- function (seed) 
gen_col(seed, nd = 450, ns = 400, m = 25, Nsub = 40, per = 4, mu = -3.3, sig = 0.3, su = 0.5, sa = 0.6, nf = 12) 
mkd0 <- mkd
mkd <- function(g, s) if (g == "rare") L3(s) else mkd0(g, s)
