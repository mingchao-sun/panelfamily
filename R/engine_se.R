# Covariance matrices shared by the panel estimators.
#
# Inputs (from pf_wls): Xw = sqrt(w) * X (rows), ew = sqrt(w) * residual, XtXi = (Xw'Xw)^-1.
# Scores: S_i = Xw_i * ew_i (the weighted score of observation i).
#
# type:
#   classical            sigma^2 (Xw'Xw)^-1, sigma^2 = sum(ew^2) / df_resid
#   HC0, HC1, HC2, HC3   heteroskedasticity-robust sandwich (HC1 factor n / (n - k_hc))
#   clusterUnit          cluster-robust by unit, G/(G-1) * (n-1)/(n-k_hc)
#   clusterTime          cluster-robust by period, same correction
#   clusterTwoway        Cameron, Gelbach and Miller (2011): V(unit) + V(time) - V(unit x time)
#
# k_hc is the number of regressors used in the small-sample factors (absorbed effects are not counted,
# as in plm). df_resid is used only by the classical formula.
pf_vcov <- function(Xw, ew, XtXi, type, gi = NULL, ti = NULL, k_hc = ncol(Xw), df_resid = nrow(Xw) - ncol(Xw)) {
    n <- nrow(Xw)
    if (type == "classical") return(XtXi * sum(ew^2) / df_resid)
    S <- Xw * ew
    h <- rowSums((Xw %*% XtXi) * Xw)
    if (type %in% c("HC0", "HC1", "HC2", "HC3")) {
        fac <- switch(type,
                      HC0 = rep(1, n),
                      HC1 = rep(n / (n - k_hc), n),
                      HC2 = 1 / (1 - h),
                      HC3 = 1 / (1 - h)^2)
        meat <- crossprod(S * sqrt(fac))
        return(XtXi %*% meat %*% XtXi)
    }
    cl <- function(g) {
        G <- length(unique(g))
        sg <- rowsum(S, as.integer(factor(g)))
        meat <- crossprod(sg) * (G / (G - 1)) * ((n - 1) / (n - k_hc))
        XtXi %*% meat %*% XtXi
    }
    if (type == "clusterUnit") return(cl(gi))
    if (type == "clusterTime") return(cl(ti))
    if (type == "clusterTwoway") {
        pair <- paste(gi, ti, sep = "\u001f")
        Vu <- cl(gi)
        Vt <- cl(ti)
        Vut <- cl(pair)
        return(Vu + Vt - Vut)
    }
    stop("Unknown covariance type: ", type)
}

# Names the covariance matrix with the regressor names (the estimators index it by name).
pf_vcov_named <- function(Xw, ew, XtXi, type, gi = NULL, ti = NULL, k_hc = ncol(Xw), df_resid = nrow(Xw) - ncol(Xw)) {
    V <- pf_vcov(Xw, ew, XtXi, type, gi = gi, ti = ti, k_hc = k_hc, df_resid = df_resid)
    V <- as.matrix(V)
    dimnames(V) <- list(colnames(Xw), colnames(Xw))
    V
}
