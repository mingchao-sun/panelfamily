# Numerical checks against reference packages: plm (within and pooling estimators), lm and sandwich.

tol <- 1e-8

# Drops units observed in one period, as the module does before estimating unit effects.
nosingle <- function(d) d[ave(seq_len(nrow(d)), d$firm, FUN = length) > 1, ]

test_that("pooled OLS equals lm, and the robust errors equal sandwich", {
    skip_if_not_installed("sandwich")
    d <- rd("sim_panel.csv")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    l <- lm(y ~ x1 + x2, data = d)
    fit <- pf_estimate(p, "y", c("x1", "x2"), "pooled", se = "classical")
    expect_equal(fit$coef$est, unname(coef(l)), tolerance = tol)
    expect_equal(fit$coef$se, unname(sqrt(diag(vcov(l)))), tolerance = tol)
    expect_equal(fit$stats$r2, summary(l)$r.squared, tolerance = tol)
    expect_equal(fit$stats$adjr2, summary(l)$adj.r.squared, tolerance = tol)
    expect_equal(fit$stats$sigma, summary(l)$sigma, tolerance = tol)
    for (ty in c("HC0", "HC1", "HC2", "HC3")) {
        f <- pf_estimate(p, "y", c("x1", "x2"), "pooled", se = ty)
        expect_equal(f$coef$se, unname(sqrt(diag(sandwich::vcovHC(l, type = ty)))), tolerance = tol, info = ty)
    }
    f <- pf_estimate(p, "y", c("x1", "x2"), "pooled", se = "clusterUnit")
    expect_equal(f$coef$se, unname(sqrt(diag(sandwich::vcovCL(l, cluster = ~firm)))), tolerance = tol)
    f <- pf_estimate(p, "y", c("x1", "x2"), "pooled", se = "clusterTwoway")
    expect_equal(f$coef$se, unname(sqrt(diag(sandwich::vcovCL(l, cluster = ~firm + year)))), tolerance = 1e-6)
})

test_that("pooled OLS with time dummies equals lm with year factor", {
    d <- rd("sim_panel_unbalanced.csv")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    l <- lm(y ~ x1 + x2 + factor(year), data = d)
    fit <- pf_estimate(p, "y", c("x1", "x2"), "pooled", timeFE = TRUE)
    expect_equal(fit$coef$est, unname(coef(l))[1:3], tolerance = tol)
    expect_equal(fit$coef$se, unname(sqrt(diag(vcov(l)))[1:3]), tolerance = tol)
})

test_that("unit fixed effects equal plm within (balanced and unbalanced)", {
    skip_if_not_installed("plm")
    for (f in c("sim_panel.csv", "sim_panel_unbalanced.csv")) {
        d <- nosingle(rd(f))
        pd <- plm::pdata.frame(d, index = c("firm", "year"))
        fp <- plm::plm(y ~ x1 + x2, data = pd, model = "within")
        p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
        fe <- pf_estimate(p, "y", c("x1", "x2"), "unit", se = "classical")
        expect_equal(fe$coef$est, unname(coef(fp)), tolerance = tol, info = f)
        expect_equal(fe$coef$se, unname(sqrt(diag(vcov(fp)))), tolerance = tol, info = f)
        expect_equal(fe$stats$r2w, summary(fp)$r.squared[["rsq"]], tolerance = tol, info = f)
        pooled <- plm::plm(y ~ x1 + x2, data = pd, model = "pooling")
        ft <- plm::pFtest(fp, pooled)
        expect_equal(fe$ftest$F, unname(ft$statistic), tolerance = tol, info = f)
        expect_equal(fe$ftest$p, unname(ft$p.value), tolerance = 1e-10, info = f)
    }
})

test_that("unit fixed effects robust and cluster errors equal plm", {
    skip_if_not_installed("plm")
    d <- nosingle(rd("sim_panel_unbalanced.csv"))
    pd <- plm::pdata.frame(d, index = c("firm", "year"))
    fp <- plm::plm(y ~ x1 + x2, data = pd, model = "within")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    hc1 <- plm::vcovHC(fp, method = "white1", type = "HC1")
    fe <- pf_estimate(p, "y", c("x1", "x2"), "unit", se = "HC1")
    expect_equal(fe$coef$se, unname(sqrt(diag(hc1))), tolerance = tol)
    # plm's arellano estimator returns the uncorrected cluster sandwich for type HC0 (its HC1 only multiplies by n/(n-k)).
    # The module uses the Stata correction G/(G-1) * (n-1)/(n-k) for clusters, the same as sandwich::vcovCL.
    cl0 <- plm::vcovHC(fp, method = "arellano", type = "HC0", cluster = "group")
    G <- length(unique(d$firm)); n <- nrow(d); k <- 2
    fe <- pf_estimate(p, "y", c("x1", "x2"), "unit", se = "clusterUnit")
    expect_equal(fe$coef$se, unname(sqrt(diag(cl0) * G / (G - 1) * (n - 1) / (n - k))), tolerance = tol)
})

test_that("two-way fixed effects equal plm twoways and lm with both sets of dummies", {
    skip_if_not_installed("plm")
    d <- nosingle(rd("sim_panel_unbalanced.csv"))
    pd <- plm::pdata.frame(d, index = c("firm", "year"))
    fp <- plm::plm(y ~ x1 + x2, data = pd, model = "within", effect = "twoways")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    fe <- pf_estimate(p, "y", c("x1", "x2"), "twoway", se = "classical")
    expect_equal(fe$coef$est, unname(coef(fp)), tolerance = tol)
    l <- lm(y ~ x1 + x2 + factor(firm) + factor(year), data = d)
    expect_equal(fe$coef$est, unname(coef(l)[c("x1", "x2")]), tolerance = tol)
    pooled_t <- plm::plm(y ~ x1 + x2 + factor(year), data = pd, model = "pooling")
    ft <- plm::pFtest(fp, pooled_t)
    expect_equal(fe$ftest$F, unname(ft$statistic), tolerance = tol)
})

test_that("within R2 and the F test are consistent with the dummy regression", {
    d <- rd("sim_panel.csv")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    fe <- pf_estimate(p, "y", c("x1", "x2"), "unit", se = "classical")
    l <- lm(y ~ x1 + x2 + factor(firm), data = d)
    expect_equal(fe$coef$est, unname(coef(l)[c("x1", "x2")]), tolerance = tol)
    expect_equal(fe$coef$se, unname(sqrt(diag(vcov(l)))[c("x1", "x2")]), tolerance = tol)
    expect_true(fe$stats$r2o >= 0 && fe$stats$r2o <= 1)
    expect_equal(fe$stats$sigma, sqrt(sum(residuals(l)^2) / l$df.residual), tolerance = tol)
    expect_equal(fe$stats$df, l$df.residual, tolerance = tol)
    lr <- lm(y ~ x1 + x2, data = d)
    Fst <- ((sum(residuals(lr)^2) - sum(residuals(l)^2)) / (length(unique(d$firm)) - 1)) / (sum(residuals(l)^2) / l$df.residual)
    expect_equal(fe$ftest$F, Fst, tolerance = tol)
})

test_that("weighted pooled OLS equals lm with weights, and weighted unit FE equals weighted least squares with dummies", {
    d <- rd("sim_panel.csv")
    d$w <- 1 + d$x2^2
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year", weights = "w")
    l <- lm(y ~ x1 + x2, data = d, weights = w)
    fit <- pf_estimate(p, "y", c("x1", "x2"), "pooled", se = "classical")
    expect_equal(fit$coef$est, unname(coef(l)), tolerance = tol)
    expect_equal(fit$coef$se, unname(sqrt(diag(vcov(l)))), tolerance = tol)
    # The weighted within estimator is weighted least squares with unit dummies (checked here with lm).
    # plm's weighted within uses unweighted demeaning, a different estimator; it is not used as the reference.
    lw <- lm(y ~ x1 + x2 + factor(firm), data = d, weights = w)
    fe <- pf_estimate(p, "y", c("x1", "x2"), "unit", se = "classical")
    expect_equal(fe$coef$est, unname(coef(lw)[c("x1", "x2")]), tolerance = tol)
    expect_equal(fe$coef$se, unname(sqrt(diag(vcov(lw)))[c("x1", "x2")]), tolerance = tol)
})
