# Milestone M2: random effects, specification tests and the comparison, against plm and sandwich.

m2_sample <- function(f) {
    d <- rd(f)
    tb <- table(d$firm)
    d[d$firm %in% as.integer(names(tb)[tb > 1]), ]
}

test_that("random effects equals plm (Swamy-Arora, balanced and unbalanced)", {
    skip_if_not_installed("plm")
    for (f in c("sim_panel.csv", "sim_panel_unbalanced.csv")) {
        d <- m2_sample(f)
        pd <- plm::pdata.frame(d, index = c("firm", "year"))
        p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
        re <- pf_re(p, "y", c("x1", "x2"), se = "classical")
        rp <- plm::plm(y ~ x1 + x2, data = pd, model = "random", random.method = "swar")
        expect_equal(re$comps$idios_sd^2, rp$ercomp$sigma2[["idios"]], tolerance = 1e-8, info = f)
        expect_equal(re$comps$unit_sd^2, rp$ercomp$sigma2[["id"]], tolerance = 1e-8, info = f)
        expect_equal(re$coef$est, unname(coef(rp)), tolerance = 1e-8, info = f)
        expect_equal(re$coef$se, unname(sqrt(diag(vcov(rp)))), tolerance = 1e-8, info = f)
    }
})

test_that("Breusch-Pagan and Honda LM tests equal plm, for unit and period effects", {
    skip_if_not_installed("plm")
    for (f in c("sim_panel.csv", "sim_panel_unbalanced.csv")) {
        d <- m2_sample(f)
        pd <- plm::pdata.frame(d, index = c("firm", "year"))
        p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
        pl <- plm::plm(y ~ x1 + x2, data = pd, model = "pooling")
        for (e in c("individual", "time")) {
            pe <- if (e == "individual") "individual" else "time"
            b <- pf_bp_lm(p, "y", c("x1", "x2"), e)
            ho <- plm::plmtest(pl, effect = pe, type = "honda")
            bp <- plm::plmtest(pl, effect = pe, type = "bp")
            expect_equal(b$LM, unname(ho$statistic), tolerance = 1e-8, info = paste(f, e))
            expect_equal(b$bp, unname(bp$statistic), tolerance = 1e-8, info = paste(f, e))
            expect_equal(b$bp_p, unname(bp$p.value), tolerance = 1e-8, info = paste(f, e))
        }
    }
})

test_that("classical Hausman test equals plm::phtest (absolute value convention)", {
    skip_if_not_installed("plm")
    for (f in c("sim_panel.csv", "sim_panel_unbalanced.csv")) {
        d <- m2_sample(f)
        pd <- plm::pdata.frame(d, index = c("firm", "year"))
        p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
        fe <- pf_estimate(p, "y", c("x1", "x2"), "unit", se = "classical")
        re <- pf_re(p, "y", c("x1", "x2"), se = "classical")
        h <- pf_hausman(fe, re, c("x1", "x2"))
        fp <- plm::plm(y ~ x1 + x2, data = pd, model = "within")
        rp <- plm::plm(y ~ x1 + x2, data = pd, model = "random", random.method = "swar")
        ph <- plm::phtest(fp, rp)
        expect_equal(h$stat, unname(ph$statistic), tolerance = 1e-6, info = f)
        expect_equal(h$p, unname(ph$p.value), tolerance = 1e-6, info = f)
    }
})

test_that("the simulated panel shows the non-positive-definite case, flagged for the user", {
    d <- m2_sample("sim_panel.csv")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    fe <- pf_estimate(p, "y", c("x1", "x2"), "unit", se = "classical")
    re <- pf_re(p, "y", c("x1", "x2"), se = "classical")
    h <- pf_hausman(fe, re, c("x1", "x2"))
    expect_false(h$pd)
    expect_gt(h$stat, 0)
})

test_that("Wooldridge serial correlation equals plm up to the documented small-sample factor", {
    skip_if_not_installed("plm")
    d <- m2_sample("sim_panel.csv")
    pd <- plm::pdata.frame(d, index = c("firm", "year"))
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    w <- pf_wooldridge(p, "y", c("x1", "x2"))
    pw <- plm::pwartest(plm::plm(y ~ x1 + x2, data = pd, model = "within"))
    # plm uses the uncorrected Arellano sandwich; the module uses G/(G-1) * (n-1)/(n-k).
    n <- w$pairs; G <- length(unique(p$gi)); k <- 2
    factor <- G / (G - 1) * (n - 1) / (n - k)
    expect_equal(w$F * factor, unname(pw$statistic), tolerance = 1e-6)
    expect_equal(w$df2, G - 1)
})

test_that("the Mundlak robust Hausman test equals a clustered Wald test (HC1, the module convention)", {
    skip_if_not_installed("sandwich")
    d <- m2_sample("sim_panel_unbalanced.csv")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    m <- pf_mundlak(p, "y", c("x1", "x2"))
    lmm <- lm(y ~ x1 + x2 + I(ave(x1, firm)) + I(ave(x2, firm)), data = d)
    V <- sandwich::vcovCL(lmm, cluster = d$firm, type = "HC1")
    cf <- coef(lmm)[4:5]
    W <- drop(t(cf) %*% solve(V[4:5, 4:5]) %*% cf)
    expect_equal(m$W, W, tolerance = 1e-8)
    expect_equal(m$df, 2L)
})

test_that("the analyses run through their generated functions", {
    d <- rd("sim_panel_unbalanced.csv")
    r <- re(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), se = "clusterUnit")
    expect_equal(nrow(r$coef$asDF), 3L)
    expect_equal(r$model$asDF$waldDf, 2L)
    expect_true(all(is.finite(r$coef$asDF$se)))
    expect_equal(r$components$asDF$value[1] > 0, TRUE)

    t <- ptests(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"))
    tt <- t$tests$asDF
    expect_equal(nrow(tt), 7L)   # Breusch-Pagan, Honda, heteroskedasticity, Wooldridge (2 forms), Hausman, Mundlak
    expect_equal(nrow(t$gammas$asDF), 2L)

    cmp <- pcompare(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"))
    cc <- cmp$compare$asDF
    expect_equal(nrow(cc), 3L)
    expect_true(is.na(cc$fEst[cc$term == "Intercept"]))
    p0 <- pf_drop_singletons(pf_prepare(d, c("y", "x1", "x2"), "firm", "year"))$p
    expect_equal(cc$pEst[cc$term == "x1"], pf_estimate(p0, "y", c("x1", "x2"), "pooled", se = "clusterUnit")$coef$est[2],
                 tolerance = 1e-10)
})

test_that("errors for the new analyses are clear", {
    d <- rd("sim_panel.csv")
    expect_error(re(data = d, unit = "firm", time = "year", dep = "y", covs = "y"), "cannot also be a regressor")
    expect_error(ptests(data = d, unit = "firm", time = "year", dep = "y", covs = character(0)), "at least one regressor")
    d2 <- d
    d2$grp <- as.numeric(d2$firm > 30)   # varies across units, constant within each unit
    expect_error(ptests(data = d2, unit = "firm", time = "year", dep = "y", covs = "grp"),
                 "does not vary within")
    expect_error(pcompare(data = d2, unit = "firm", time = "year", dep = "y", covs = "grp"),
                 "does not vary within")
    expect_equal(nrow(re(data = d2, unit = "firm", time = "year", dep = "y", covs = "grp")$coef$asDF), 2L)
})
test_that("random effects with a time-invariant regressor equals plm", {
    skip_if_not_installed("plm")
    d <- m2_sample("sim_panel_unbalanced.csv")
    d$grp <- as.numeric(d$firm > 30)
    pd <- plm::pdata.frame(d, index = c("firm", "year"))
    p <- pf_prepare(d, c("y", "x1", "grp"), "firm", "year")
    re <- pf_re(p, "y", c("x1", "grp"), se = "classical")
    rp <- plm::plm(y ~ x1 + grp, data = pd, model = "random", random.method = "swar")
    expect_equal(re$coef$est, unname(coef(rp)), tolerance = 1e-8)
    expect_equal(re$comps$unit_sd^2, rp$ercomp$sigma2[["id"]], tolerance = 1e-8)
    expect_equal(re$comps$idios_sd^2, rp$ercomp$sigma2[["idios"]], tolerance = 1e-8)
})

