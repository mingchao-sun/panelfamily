# Random effects and specification tests (milestone M2). Base R only.
# Conventions follow plm (Swamy-Arora with the unbalanced formulas of dfcor = 3, Honda and Breusch-Pagan LM,
# Wooldridge's serial correlation test) except where noted in the analyses.

# Unit means (rows = units 1..N) of the columns of M, given the unit index gi.
pf_unit_means <- function(M, gi) {
    M <- as.matrix(M)
    rowsum(M, gi) / tabulate(gi)
}

# Swamy-Arora variance components for the one-way random effects model (unbalanced panels included).
#   within residual SS -> sigma_nu^2 = SS_w / (NT - N - K)
#   between regression of unit means, weighted by T_i (plm's between model) -> SS_b = sum T_i u_i^2
#   sigma_mu^2 solves E[SS_b] = (N - p) sigma_nu^2 + (NT - tr(G C)) sigma_mu^2,
#   with p = regressors incl. intercept, G = (Xb'DXb)^-1, C = Xb'D^2 Xb, D = diag(T_i).
# The unit-level trace terms avoid an N x N matrix.
pf_swar <- function(p, dep, covs) {
    gi <- p$gi; N <- p$N; NT <- p$n; K <- length(covs)
    Ti <- tabulate(gi, nbins = N)
    # Within regression: only regressors that vary within units (time-invariant ones are not identified there, as in plm).
    Zd <- pf_demean(cbind(p$M[, dep], p$M[, covs, drop = FALSE]), gi)
    vary <- vapply(covs, function(v) {
        x <- p$M[, v]
        max(abs(x - ave(x, gi))) > 1e-9 * max(1, max(abs(x)))
    }, logical(1))
    Kw <- sum(vary)
    if (Kw > 0) {
        fw <- pf_wls(Zd[, 1 + which(vary), drop = FALSE], Zd[, 1])
        if (is.null(fw)) pf_stop(xl("The regressors are collinear: remove one of them."))
        rss_w <- fw$rss
    } else {
        rss_w <- sum(Zd[, 1]^2)
    }
    Mm <- pf_unit_means(cbind(p$M[, dep], 1, p$M[, covs, drop = FALSE]), gi)
    colnames(Mm) <- c(dep, "Intercept", covs)
    ym <- Mm[, dep]
    Xb <- Mm[, c("Intercept", covs), drop = FALSE]
    fb <- pf_wls(Xb, ym, w = Ti)
    if (is.null(fb)) pf_stop(xl("The regressors are collinear: remove one of them."))
    S <- crossprod(Xb, Ti * Xb)
    G <- solve(S)
    C <- crossprod(Xb, (Ti^2) * Xb)
    pb <- ncol(Xb)
    mw_nu <- NT - N - Kw
    mb_nu <- N - pb
    mb_eta <- NT - sum(diag(G %*% C))
    if (mw_nu <= 0 || mb_eta <= 0) pf_stop(xl("Too few observations for random effects."))
    nu <- rss_w / mw_nu
    mu_raw <- (fb$rss - mb_nu * nu) / mb_eta
    floored <- mu_raw < 0
    mu <- max(mu_raw, 0)
    list(nu = nu, mu = mu, floored = floored, Ti = Ti, N = N, NT = NT)
}

# Random effects (GLS by quasi-demeaning with the Swamy-Arora components). The intercept is transformed too,
# as in plm and Stata. Variance: classical or robust, as for the other estimators.
pf_re <- function(p, dep, covs, se = "classical", level = 0.95, method = "swar") {
    sv <- if (method == "walhus") pf_walhus(p, dep, covs) else pf_swar(p, dep, covs)
    gi <- p$gi; N <- p$N; n <- p$n
    theta_unit <- 1 - sqrt(sv$nu / (sv$Ti * sv$mu + sv$nu))
    theta <- theta_unit[gi]
    M <- cbind(p$M[, dep], 1, p$M[, covs, drop = FALSE])
    colnames(M)[1:2] <- c(dep, "Intercept")
    Mm <- pf_unit_means(M, gi)[gi, , drop = FALSE]
    Tr <- M - theta * Mm
    xn <- c("Intercept", covs)
    fit <- pf_wls(Tr[, xn, drop = FALSE], Tr[, dep])
    if (is.null(fit)) pf_stop(xl("The regressors are collinear: remove one of them."))
    k <- length(xn)
    df <- n - k
    if (df <= 0) pf_stop(xl("Too few observations for this model."))
    V <- pf_vcov_named(fit$Xw, fit$ew, fit$XtXi, se, gi = gi, ti = p$ti, k_hc = k, df_resid = df)
    G <- switch(se, clusterUnit = N, clusterTime = p$Tn, clusterTwoway = min(N, p$Tn), NA_real_)
    dfT <- if (is.na(G)) df else G - 1
    seV <- sqrt(pmax(diag(V), 0))
    est <- fit$beta
    tv <- est / seV
    pv <- 2 * stats::pt(-abs(tv), dfT)
    qq <- stats::qt(1 - (1 - level) / 2, dfT)
    coef <- data.frame(term = names(est), est = est, se = seV, t = tv, p = pv,
                       lo = est - qq * seV, hi = est + qq * seV, stringsAsFactors = FALSE)
    # Overall R-squared: squared correlation of the fitted values with y in the original data (Stata's definition).
    xb <- as.vector(cbind(1, p$M[, covs, drop = FALSE]) %*% est)
    r2o <- stats::cor(p$M[, dep], xb)^2
    # Wald test of the slopes (joint test that all regressors are zero).
    bs <- est[covs]; Vs <- V[covs, covs, drop = FALSE]
    wald <- drop(t(bs) %*% solve(Vs) %*% bs)
    list(coef = coef, V = V,
         stats = list(n = n, N = N, Tn = p$Tn, k = k, df = df, sigma = sqrt(fit$rss / df),
                      r2o = r2o, wald = wald, wald_df = length(covs),
                      wald_p = stats::pchisq(wald, length(covs), lower.tail = FALSE)),
         comps = list(idios_sd = sqrt(sv$nu), unit_sd = sqrt(sv$mu),
                      rho = sv$mu / (sv$mu + sv$nu), theta_min = min(theta_unit), theta_max = max(theta_unit),
                      floored = sv$floored))
}

# Honda and Breusch-Pagan Lagrange multiplier tests for the one-way effect (pooled OLS residuals), as in plm.
# effect = "individual" tests unit effects, "time" tests period effects.
pf_bp_lm <- function(p, dep, covs, effect = c("individual", "time", "twoways")) {
    effect <- match.arg(effect)
    if (effect == "twoways") {
        b1 <- pf_bp_lm(p, dep, covs, "individual")
        b2 <- pf_bp_lm(p, dep, covs, "time")
        LM <- (b1$LM + b2$LM) / sqrt(2)
        bp <- b1$LM^2 + b2$LM^2
        return(list(LM = LM, honda_p = stats::pnorm(LM, lower.tail = FALSE), bp = bp,
                    bp_p = stats::pchisq(bp, 2, lower.tail = FALSE), n = b1$n, groups = NA_integer_))
    }
    fit <- pf_wls(cbind(Intercept = 1, p$M[, covs, drop = FALSE]), p$M[, dep])
    if (is.null(fit)) pf_stop(xl("The regressors are collinear: remove one of them."))
    e <- fit$ew
    g <- if (effect == "individual") p$gi else p$ti
    Tg <- tabulate(g)
    NT <- length(e)
    S <- rowsum(e, g)
    A1 <- sum(S^2) / sum(e^2) - 1
    M11 <- sum(Tg^2)
    LM <- NT / sqrt(2 * (M11 - NT)) * A1
    list(LM = LM, honda_p = stats::pnorm(LM, lower.tail = FALSE),
         bp = LM^2, bp_p = stats::pchisq(LM^2, 1, lower.tail = FALSE), n = NT, groups = length(Tg))
}

# Wooldridge's test for first-order serial correlation in the idiosyncratic errors of the FE model.
# Residuals of the within regression are regressed on their lag; H0: rho = -1/(T - 1). The statistic is
# F(1, N - 1) with unit-clustered standard errors. Only consecutive periods
# of the same unit form a pair; this differs from plm, which pairs the previous row, when periods are missing.
# The unit-clustered variance uses the module's small-sample factor, so the statistic differs from the plm function pwartest
# (which uses the uncorrected sandwich) by G/(G-1) * (n-1)/(n-k).
pf_wooldridge <- function(p, dep, covs) {
    Z <- pf_demean(cbind(p$M[, dep], p$M[, covs, drop = FALSE]), p$gi)
    fw <- pf_wls(Z[, -1, drop = FALSE], Z[, 1])
    if (is.null(fw)) pf_stop(xl("The regressors are collinear: remove one of them."))
    e <- fw$ew
    key <- paste(p$gi, p$ti, sep = "\u001f")
    lag <- match(paste(p$gi, p$ti - 1, sep = "\u001f"), key)
    pr <- which(!is.na(lag))
    if (length(pr) < 3) pf_stop(xl("Too few consecutive periods to test for serial correlation."))
    et <- e[pr]; el <- e[lag[pr]]
    fa <- pf_wls(cbind(Intercept = 1, lagged = el), et)
    if (is.null(fa)) pf_stop(xl("The regressors are collinear: remove one of them."))
    gu <- p$gi[pr]
    V <- pf_vcov_named(fa$Xw, fa$ew, fa$XtXi, "clusterUnit", gi = gu, k_hc = 2, df_resid = length(et) - 2)
    rho <- fa$beta["lagged"]
    se <- sqrt(V["lagged", "lagged"])
    rho0 <- -1 / (p$Tn - 1)
    Fs <- ((rho - rho0) / se)^2
    df2 <- length(unique(gu)) - 1
    list(F = unname(Fs), df1 = 1, df2 = df2, p = stats::pf(Fs, 1, df2, lower.tail = FALSE),
         rho = unname(rho), rho0 = rho0, pairs = length(pr))
}

# Wooldridge (2002) serial correlation test in the form used by Stata's xtserial (Drukker, 2003):
# regress the first differences of the dependent variable on the first differences of the regressors (no constant),
# regress the residuals on their lagged residuals (no constant), and test that the coefficient is -1/2, with unit-clustered
# standard errors. Only consecutive periods of the same unit form a difference or a pair.
# The same steps reproduce the published xtserial example (Drukker, 2003, nlswork: F(1, 1472) = 88.485) in Stata.
pf_wooldridge_fd <- function(p, dep, covs) {
    M <- p$M[, c(dep, covs), drop = FALSE]
    key <- paste(p$gi, p$ti, sep = "\u001f")
    lag <- match(paste(p$gi, p$ti - 1, sep = "\u001f"), key)
    have <- which(!is.na(lag))
    if (length(have) < 3) pf_stop(xl("Too few consecutive periods to test for serial correlation."))
    dif <- M[have, , drop = FALSE] - M[lag[have], , drop = FALSE]
    fd <- pf_wls(dif[, covs, drop = FALSE], dif[, dep])
    if (is.null(fd)) pf_stop(xl("The regressors are collinear: remove one of them."))
    efd <- rep(NA_real_, nrow(M))
    efd[have] <- fd$ew
    pr <- which(!is.na(lag) & !is.na(efd) & !is.na(efd[lag]))
    if (length(pr) < 3) pf_stop(xl("Too few consecutive periods to test for serial correlation."))
    et <- efd[pr]; el <- efd[lag[pr]]
    fa <- pf_wls(cbind(lagged = el), et)
    if (is.null(fa)) pf_stop(xl("The regressors are collinear: remove one of them."))
    gu <- p$gi[pr]
    V <- pf_vcov_named(fa$Xw, fa$ew, fa$XtXi, "clusterUnit", gi = gu, k_hc = 1, df_resid = length(et) - 1)
    rho <- fa$beta["lagged"]
    se <- sqrt(V["lagged", "lagged"])
    rho0 <- -0.5
    Fs <- ((rho - rho0) / se)^2
    df2 <- length(unique(gu)) - 1
    list(F = unname(Fs), df1 = 1, df2 = df2, p = stats::pf(Fs, 1, df2, lower.tail = FALSE),
         rho = unname(rho), rho0 = rho0, pairs = length(pr))
}

# Mundlak (1978) form of the Hausman test that is robust to heteroskedasticity and serial correlation:
# add the unit means of the time-varying regressors to pooled OLS and test that their coefficients are zero,
# with unit-clustered standard errors. Under H0 the fixed effects and random effects estimators agree.
pf_mundlak <- function(p, dep, covs) {
    Xc <- p$M[, covs, drop = FALSE]
    Xbar <- pf_unit_means(Xc, p$gi)[p$gi, , drop = FALSE]
    colnames(Xbar) <- paste0("mean_", covs)
    X <- cbind(Intercept = 1, Xc, Xbar)
    fit <- pf_wls(X, p$M[, dep])
    if (is.null(fit)) pf_stop(xl("A regressor does not vary within units, so the Mundlak test cannot be computed."))
    K <- length(covs)
    V <- pf_vcov_named(fit$Xw, fit$ew, fit$XtXi, "clusterUnit", gi = p$gi, k_hc = ncol(X), df_resid = p$n - ncol(X))
    idx <- (ncol(X) - K + 1):ncol(X)
    g <- fit$beta[idx]
    Vg <- V[idx, idx, drop = FALSE]
    W <- drop(t(g) %*% solve(Vg) %*% g)
    list(W = W, df = K, p = stats::pchisq(W, K, lower.tail = FALSE),
         gamma = data.frame(term = covs, est = unname(g), se = unname(sqrt(diag(Vg))), stringsAsFactors = FALSE))
}

# Classical Hausman test: (b_FE - b_RE)' (V_FE - V_RE)^-1 (b_FE - b_RE) over the common slopes.
pf_hausman <- function(fe, re, covs) {
    bf <- fe$coef$est[match(covs, fe$coef$term)]
    br <- re$coef$est[match(covs, re$coef$term)]
    Vf <- fe$V[covs, covs, drop = FALSE]
    Vr <- re$V[covs, covs, drop = FALSE]
    d <- bf - br
    dV <- Vf - Vr
    # Under H0 the difference Var(FE) - Var(RE) is positive definite. When it is not (as here, if the
    # random effects estimator is the less precise one), the statistic uses the absolute value, as the plm function phtest does,
    # and the caller must report it: the classical test is then unreliable.
    ev <- eigen(dV, symmetric = TRUE, only.values = TRUE)$values
    pd <- min(ev) > 0
    stat <- drop(t(d) %*% solve(dV) %*% d)
    if (!pd) stat <- abs(stat)
    list(stat = stat, df = length(covs), p = stats::pchisq(stat, length(covs), lower.tail = FALSE), pd = pd)
}

# The fixed effects tests need regressors that vary within units; the message matches the fixed effects analysis.
pf_check_within <- function(p, covs) {
    for (v in covs) {
        x <- p$M[, v]
        wv <- x - ave(x, p$gi)
        if (max(abs(wv)) < 1e-9 * max(1, max(abs(x))))
            pf_stop(sprintf(xl("'%s' does not vary within the groups defined by the fixed effects, so it cannot be estimated with them."), v))
    }
    invisible(NULL)
}

# Wallace-Hussain variance components: quadratic forms of the pooled OLS residuals, as plm's "walhus" (unbalanced
# formulas). With Z the pooled regressors, C = (Z'Z)^-1, S_B = Z'BZ = sum_i T_i zbar_i zbar_i' and
# S_G = Z'GZ = sum_i T_i^2 zbar_i zbar_i', where B is the unit-mean operator and G = diag(T_i) B:
#   E[SS_w] = sigma_nu^2 (NT - N - p + tr(C S_B)) + sigma_mu^2 tr(C (Z'Z - S_B) C S_G)
#   E[SS_b] = sigma_nu^2 (N - tr(C S_B))          + sigma_mu^2 (NT - 2 tr(C S_G) + tr(C S_B C S_G))
pf_walhus <- function(p, dep, covs) {
    gi <- p$gi; N <- p$N; NT <- p$n
    Z <- cbind(Intercept = 1, p$M[, covs, drop = FALSE])
    fit <- pf_wls(Z, p$M[, dep])
    if (is.null(fit)) pf_stop(xl("The regressors are collinear: remove one of them."))
    e <- fit$ew
    pz <- ncol(Z)
    Ti <- tabulate(gi, nbins = N)
    Zs <- rowsum(Z, gi)
    ZZ <- crossprod(Z)
    C <- solve(ZZ)
    S_B <- crossprod(Zs, Zs / Ti)
    S_G <- crossprod(Zs)
    trCSB <- sum(diag(C %*% S_B))
    Mw_nu <- NT - N - pz + trCSB
    Mw_eta <- sum(diag(C %*% (ZZ - S_B) %*% C %*% S_G))
    Mb_nu <- N - trCSB
    Mb_eta <- NT - 2 * sum(diag(C %*% S_G)) + sum(diag(C %*% S_B %*% C %*% S_G))
    if (Mw_nu <= 0) pf_stop(xl("Too few observations for random effects."))
    quad_w <- sum((e - ave(e, gi))^2)
    ebar <- rowsum(e, gi) / Ti
    quad_b <- sum(Ti * ebar^2)
    if (p$n == N * p$Tn) {
        # Balanced panels: plm's balanced convention (dfcor = 1), which differs from the unbalanced formulas.
        nu <- quad_w / (NT - N)
        mu_raw <- (quad_b - N * nu) / NT
    } else {
        sol <- solve(matrix(c(Mw_nu, Mw_eta, Mb_nu, Mb_eta), 2, 2, byrow = TRUE), c(quad_w, quad_b))
        nu <- sol[1]
        mu_raw <- sol[2]
    }
    if (nu <= 0) pf_stop(xl("The estimated idiosyncratic variance is not positive; the random effects model cannot be estimated."))
    list(nu = nu, mu = max(mu_raw, 0), floored = mu_raw < 0, Ti = Ti, N = N, NT = NT)
}

# Modified Wald test for groupwise heteroskedasticity of the fixed effects residuals (Greene, 2000, p. 598),
# in the form implemented by Stata's xttest3 (checked to reproduce xttest3 on the simulated unbalanced panel):
#   s_i^2 = SS_i / T_i (unit variance),  s^2 = SS / NT (pooled variance, divisor n),
#   v_i   = sum_t (e_it^2 - s_i^2)^2 / (T_i (T_i - 1)),
#   W     = sum_i (s_i^2 - s^2)^2 / v_i,  chi2 with df = number of units with T_i >= 2.
# Units observed in one period are left out: their variance is not defined, so they contribute nothing.
pf_groupwise_het <- function(p, dep, covs) {
    gi <- p$gi; N <- p$N; NT <- p$n
    Zd <- pf_demean(cbind(p$M[, dep], p$M[, covs, drop = FALSE]), gi)
    vary <- vapply(covs, function(v) {
        x <- p$M[, v]
        max(abs(x - ave(x, gi))) > 1e-9 * max(1, max(abs(x)))
    }, logical(1))
    Kw <- sum(vary)
    if (Kw > 0) {
        fw <- pf_wls(Zd[, 1 + which(vary), drop = FALSE], Zd[, 1])
        if (is.null(fw)) pf_stop(xl("The regressors are collinear: remove one of them."))
        e <- fw$ew
    } else {
        e <- Zd[, 1]
    }
    Ti <- tabulate(gi, nbins = N)
    keep <- Ti > 1
    s2 <- sum(e^2) / NT
    e2 <- e^2
    si2 <- as.vector(rowsum(e2, gi)) / Ti
    dev2 <- (e2 - si2[gi])^2
    vi <- as.vector(rowsum(dev2, gi))[keep] / (Ti[keep] * (Ti[keep] - 1))
    W <- sum((si2[keep] - s2)^2 / vi)
    df <- sum(keep)
    list(W = W, df = df, p = stats::pchisq(W, df, lower.tail = FALSE))
}
