# Panel data engine: preparation, within transformation, least squares and descriptive statistics.
# Base R only. Notation: unit i = 1..N (gi), period t = 1..Tn (ti), observation rows n.

# Period keys: numbers and factor levels keep their order; text is sorted (numbers inside text are read as numbers).
pf_time_key <- function(x) {
    if (is.factor(x)) return(as.numeric(x))
    if (is.numeric(x)) return(as.numeric(x))
    num <- suppressWarnings(as.numeric(as.character(x)))
    if (!anyNA(num[!is.na(x)])) return(num)
    match(x, sort(unique(x)))
}

# Prepares the long panel. 'vars' are the numeric columns used in the analysis (dependent and regressors, may be empty).
# Rows with a missing value in any used column are dropped (listwise) and counted.
pf_prepare <- function(data, vars, unit, time, weights = NULL) {
    if (is.null(unit)) pf_stop(xl("Select the unit variable."))
    if (is.null(time)) pf_stop(xl("Select the time variable."))
    allv <- unique(c(vars, weights))
    num <- lapply(allv, function(v) as.numeric(jmvcore::toNumeric(data[[v]])))
    names(num) <- allv
    uid <- as.character(data[[unit]])
    tlab <- as.character(data[[time]])
    tk <- pf_time_key(data[[time]])
    ok <- !is.na(uid) & uid != "" & !is.na(tk)
    for (v in allv) ok <- ok & !is.na(num[[v]])
    if (!is.null(weights) && any(num[[weights]][ok] <= 0))
        pf_stop(xl("The weights must be positive."))
    if (!any(ok)) pf_stop(xl("No complete observations: check the unit, time and analysis variables."))
    idx <- which(ok)
    uid <- uid[idx]; tk <- tk[idx]; tlab <- tlab[idx]
    key <- paste(uid, tk, sep = "\u001f")
    dup <- which(duplicated(key))
    if (length(dup))
        pf_stop(sprintf(xl("Unit '%s' has more than one row in period '%s'. Each unit may appear only once in each period."),
                        uid[dup[1]], tlab[dup[1]]))
    M <- matrix(NA_real_, length(idx), length(allv), dimnames = list(NULL, allv))
    for (v in allv) M[, v] <- num[[v]][idx]
    ut <- sort(unique(tk))
    ti <- match(tk, ut)
    uu <- sort(unique(uid))
    gi <- match(uid, uu)
    list(M = M, w = if (is.null(weights)) NULL else M[, weights],
         gi = gi, ti = ti, n = length(idx), N = length(uu), Tn = length(ut),
         uids = uu, period_labels = tlab[match(ut, tk)],
         n_drop = sum(!ok), n_all = nrow(data), uid = uid, tk = tk, tlab = tlab)
}

# Recomputes unit and period indices after rows were removed.
pf_reindex <- function(p) {
    uu <- sort(unique(p$uid))
    ut <- sort(unique(p$tk))
    p$gi <- match(p$uid, uu)
    p$ti <- match(p$tk, ut)
    p$N <- length(uu)
    p$Tn <- length(ut)
    p$uids <- uu
    p$period_labels <- p$tlab[match(ut, p$tk)]
    p$n <- length(p$uid)
    p
}

# Drops units observed in one period only. They carry no information for unit effects;
# Stata and reghdfe drop them too, so the degrees of freedom match.
pf_drop_singletons <- function(p) {
    cnt <- tabulate(p$gi, nbins = p$N)
    keep <- cnt[p$gi] > 1
    if (all(keep)) return(list(p = p, dropped_units = 0L, dropped_rows = 0L))
    dropped_units <- sum(cnt == 1)
    dropped_rows <- sum(!keep)
    p$M <- p$M[keep, , drop = FALSE]
    if (!is.null(p$w)) p$w <- p$w[keep]
    p$uid <- p$uid[keep]; p$tk <- p$tk[keep]; p$tlab <- p$tlab[keep]
    p <- pf_reindex(p)
    list(p = p, dropped_units = dropped_units, dropped_rows = dropped_rows)
}

# Weighted group means subtracted from each column (within transformation for one set of effects).
pf_demean <- function(M, g, w = NULL) {
    M <- as.matrix(M)
    if (is.null(w)) w <- rep(1, nrow(M))
    gi <- as.integer(factor(g))
    sw <- as.vector(rowsum(w, gi))
    sm <- rowsum(M * w, gi)
    means <- sm / sw
    M - means[as.character(gi), , drop = FALSE]
}

# Removes unit and period effects together by alternating projections (unbalanced panels are handled).
pf_demean_twoway <- function(M, gu, gt, tol = 1e-11, maxit = 10000) {
    M <- as.matrix(M)
    X <- M
    scale <- max(1, max(abs(M)))
    for (it in seq_len(maxit)) {
        Xold <- X
        X <- pf_demean(X, gu)
        X <- pf_demean(X, gt)
        if (max(abs(X - Xold)) <= tol * scale) return(X)
    }
    pf_stop(xl("The two-way within transformation did not converge. Check that every unit and every period has observations."))
}

# Weighted least squares by QR. Returns NULL when the regressors are collinear.
pf_wls <- function(X, y, w = NULL) {
    X <- as.matrix(X)
    sw <- if (is.null(w)) rep(1, length(y)) else sqrt(w)
    Xw <- X * sw
    yw <- y * sw
    q <- qr(Xw)
    if (q$rank < ncol(Xw)) return(NULL)
    beta <- as.vector(qr.coef(q, yw))
    names(beta) <- colnames(X)
    XtXi <- chol2inv(qr.R(q))
    fitted <- as.vector(X %*% beta)
    ew <- as.vector(yw - Xw %*% beta)
    list(beta = beta, XtXi = XtXi, Xw = Xw, ew = ew, rss = sum(ew^2), fitted = fitted)
}

# Estimates the pooled, unit fixed effects (within) or two-way fixed effects model.
# method: "pooled", "unit" or "twoway". Returns coefficient table, statistics, F test and covariance matrix.
pf_estimate <- function(p, dep, covs, method, timeFE = FALSE, se = "classical", level = 0.95) {
    y <- p$M[, dep]
    X <- p$M[, covs, drop = FALSE]
    w <- p$w
    n <- length(y); N <- p$N; Tn <- p$Tn
    xnames <- covs
    nTime <- 0L
    if (method == "pooled") {
        Xfit <- cbind(Intercept = 1, X)
        if (timeFE && Tn > 1) {
            D <- stats::model.matrix(~ factor(p$ti))[, -1, drop = FALSE]
            colnames(D) <- paste0("time", seq_len(ncol(D)))
            Xfit <- cbind(Xfit, D)
            nTime <- ncol(D)
        }
        yfit <- y
        nAbs <- 0
    } else {
        if (method == "twoway" && !is.null(w))
            pf_stop(xl("Weights are not supported with two-way fixed effects in this version."))
        Mt <- if (method == "unit") pf_demean(cbind(y, X), p$gi, w) else pf_demean_twoway(cbind(y, X), p$gi, p$ti)
        yfit <- Mt[, 1]
        Xfit <- Mt[, -1, drop = FALSE]
        colnames(Xfit) <- xnames
        nAbs <- if (method == "unit") N else N + Tn - 1
        scl <- max(1, max(abs(cbind(y, X))))
        bad <- which(apply(abs(Xfit), 2, max) < 1e-9 * scl)
        if (length(bad))
            pf_stop(sprintf(xl("'%s' does not vary within the groups defined by the fixed effects, so it cannot be estimated with them."),
                            xnames[bad[1]]))
    }
    fit <- pf_wls(Xfit, yfit, w)
    if (is.null(fit)) pf_stop(xl("The regressors are collinear: remove one of them."))
    k <- ncol(Xfit)
    df <- n - nAbs - k
    if (df <= 0) pf_stop(xl("Too few observations for this model."))
    V <- pf_vcov_named(fit$Xw, fit$ew, fit$XtXi, se, gi = p$gi, ti = p$ti, k_hc = k, df_resid = df)
    G <- switch(se, clusterUnit = N, clusterTime = Tn, clusterTwoway = min(N, Tn), NA_real_)
    dfT <- if (is.na(G)) df else G - 1
    seV <- sqrt(pmax(diag(V), 0))
    est <- fit$beta
    tv <- est / seV
    pv <- 2 * stats::pt(-abs(tv), dfT)
    qq <- stats::qt(1 - (1 - level) / 2, dfT)
    coef <- data.frame(term = names(est), est = est, se = seV, t = tv, p = pv,
                       lo = est - qq * seV, hi = est + qq * seV, stringsAsFactors = FALSE)
    show <- seq_len(length(est) - nTime)
    rss <- fit$rss
    sigma <- sqrt(rss / df)
    if (method == "pooled") {
        ybar <- if (is.null(w)) mean(y) else sum(w * y) / sum(w)
        tss <- if (is.null(w)) sum((y - ybar)^2) else sum(w * (y - ybar)^2)
        r2 <- 1 - rss / tss
        adjr2 <- 1 - (1 - r2) * (n - 1) / df
        r2w <- r2b <- r2o <- NA_real_
    } else {
        tss_w <- if (is.null(w)) sum(yfit^2) else sum(w * yfit^2)
        r2w <- 1 - rss / tss_w
        r2 <- r2w; adjr2 <- NA_real_
        xb <- as.vector(X %*% est[xnames])
        r2o <- stats::cor(y, xb)^2
        cnt <- as.vector(rowsum(rep(1, n), p$gi))
        ym <- as.vector(rowsum(y, p$gi)) / cnt
        xm <- as.vector(rowsum(xb, p$gi)) / cnt
        r2b <- stats::cor(ym, xm)^2
    }
    ftest <- NULL
    if (method %in% c("unit", "twoway")) {
        Xr <- cbind(Intercept = 1, X)
        if (method == "twoway") {
            D <- stats::model.matrix(~ factor(p$ti))[, -1, drop = FALSE]
            Xr <- cbind(Xr, D)
        }
        rr <- pf_wls(Xr, y, w)
        if (!is.null(rr) && N > 1) {
            Fs <- ((rr$rss - rss) / (N - 1)) / (rss / df)
            ftest <- list(F = Fs, df1 = N - 1, df2 = df, p = stats::pf(Fs, N - 1, df, lower.tail = FALSE))
        }
    }
    list(coef = coef[show, , drop = FALSE], V = V[show, show, drop = FALSE],
         stats = list(n = n, N = N, Tn = Tn, k = k, df = df, nAbs = nAbs, sigma = sigma,
                      r2 = r2, adjr2 = adjr2, r2w = r2w, r2b = r2b, r2o = r2o, G = G),
         ftest = ftest, nTime = nTime)
}

# Descriptive statistics of the panel (structure, variation within and between units, gaps).
pf_structure <- function(p) {
    span <- tapply(p$ti, p$gi, function(t) max(t) - min(t) + 1)
    cnt <- tapply(p$ti, p$gi, length)
    per_unit <- as.vector(cnt)
    list(units = p$N, periods = p$Tn, n = p$n, n_all = p$n_all, dropped = p$n_drop,
         first = p$period_labels[1], last = p$period_labels[p$Tn],
         minT = min(per_unit), maxT = max(per_unit), meanT = mean(per_unit),
         balanced = p$n == p$N * p$Tn, cells_missing = p$N * p$Tn - p$n,
         gap_units = sum(as.vector(span) > per_unit), single_units = sum(per_unit == 1))
}

# Mean, overall, between and within SD of each variable (Stata xtsum conventions: between = SD of unit means,
# within = SD of x_it - mean_i + overall mean).
pf_variation <- function(p, vars) {
    out <- lapply(vars, function(v) {
        x <- p$M[, v]
        um <- as.vector(rowsum(x, p$gi)) / as.vector(rowsum(rep(1, length(x)), p$gi))
        xw <- x - um[p$gi] + mean(x)
        data.frame(variable = v, n = length(x), mean = mean(x), sd = stats::sd(x),
                   between = stats::sd(um), within = stats::sd(xw),
                   min = min(x), max = max(x), stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
}

# Units with missing periods between their first and last period.
pf_gaps <- function(p) {
    span <- as.vector(tapply(p$ti, p$gi, function(t) max(t) - min(t) + 1))
    cnt <- as.vector(tapply(p$ti, p$gi, length))
    first <- as.vector(tapply(p$ti, p$gi, min))
    last <- as.vector(tapply(p$ti, p$gi, max))
    data.frame(unit = p$uids, missing = span - cnt,
               first = p$period_labels[first], last = p$period_labels[last],
               observed = cnt, stringsAsFactors = FALSE)
}
