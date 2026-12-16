# Deferred M2 items: Wallace-Hussain, groupwise heteroskedasticity, two-way Breusch-Pagan.

test_that("Wallace-Hussain variance components and random effects equal plm, balanced and unbalanced", {
    skip_if_not_installed("plm")
    for (f in c("sim_panel.csv", "sim_panel_unbalanced.csv")) {
        d <- rd(f)
        tb <- table(d$firm); d <- d[d$firm %in% as.integer(names(tb)[tb > 1]), ]
        pd <- plm::pdata.frame(d, index = c("firm", "year"))
        p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
        wh <- pf_walhus(p, "y", c("x1", "x2"))
        rp <- plm::plm(y ~ x1 + x2, data = pd, model = "random", random.method = "walhus")
        expect_equal(wh$nu, rp$ercomp$sigma2[["idios"]], tolerance = 1e-8, info = f)
        expect_equal(wh$mu, rp$ercomp$sigma2[["id"]], tolerance = 1e-8, info = f)
        re <- pf_re(p, "y", c("x1", "x2"), se = "classical", method = "walhus")
        expect_equal(re$coef$est, unname(coef(rp)), tolerance = 1e-8, info = f)
        expect_equal(re$coef$se, unname(sqrt(diag(vcov(rp)))), tolerance = 1e-8, info = f)
    }
})

test_that("two-way Breusch-Pagan LM equals plm::plmtest", {
    skip_if_not_installed("plm")
    for (f in c("sim_panel.csv", "sim_panel_unbalanced.csv")) {
        d <- rd(f)
        tb <- table(d$firm); d <- d[d$firm %in% as.integer(names(tb)[tb > 1]), ]
        pd <- plm::pdata.frame(d, index = c("firm", "year"))
        p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
        pl <- plm::plm(y ~ x1 + x2, data = pd, model = "pooling")
        b <- pf_bp_lm(p, "y", c("x1", "x2"), "twoways")
        ho <- plm::plmtest(pl, effect = "twoways", type = "honda")
        bp <- plm::plmtest(pl, effect = "twoways", type = "bp")
        expect_equal(b$LM, unname(ho$statistic), tolerance = 1e-8, info = f)
        expect_equal(b$bp, unname(bp$statistic), tolerance = 1e-8, info = f)
        expect_equal(b$bp_p, unname(bp$p.value), tolerance = 1e-8, info = f)
    }
})

test_that("modified Wald test follows the Greene formula, and detects unit-specific variances", {
    d <- rd("sim_panel_unbalanced.csv")
    tb <- table(d$firm); d <- d[d$firm %in% as.integer(names(tb)[tb > 1]), ]
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    g <- pf_groupwise_het(p, "y", c("x1", "x2"))
    # manual computation from the within residuals
    dm <- function(v) v - ave(v, d$firm)
    Xw <- cbind(dm(d$x1), dm(d$x2)); yw <- dm(d$y)
    e <- yw - Xw %*% solve(crossprod(Xw), crossprod(Xw, yw))
    NT <- nrow(d); N <- length(unique(d$firm))
    s2 <- sum(e^2) / NT
    Ti <- as.vector(table(d$firm))
    si2 <- as.vector(tapply(e^2, d$firm, sum)) / Ti
    vi <- as.vector(tapply((e^2 - rep(si2, Ti))^2, d$firm, sum)) / (Ti * (Ti - 1))
    expect_equal(g$W, sum((si2 - s2)^2 / vi), tolerance = 1e-10)
    expect_equal(g$df, N)
    # Note: this statistic (as in Stata's xttest3) over-rejects in small T panels even when the errors are
    # homoskedastic (simulated mean about 245 against chi2(60) mean 60), so no p-value expectation is set here.

    # unit-specific error variances are detected
    set.seed(1)
    h <- d
    sc <- ifelse(h$firm %% 2 == 0, 4, 1)
    h$y <- h$y + rnorm(nrow(h)) * sc
    ph <- pf_prepare(h, c("y", "x1", "x2"), "firm", "year")
    expect_lt(pf_groupwise_het(ph, "y", c("x1", "x2"))$p, 0.001)
})

test_that("the new options run through the generated functions", {
    d <- rd("sim_panel_unbalanced.csv")
    r <- re(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), method = "walhus")
    expect_equal(nrow(r$coef$asDF), 3L)
    t <- ptests(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), bpEffect = "twoways")
    expect_equal(nrow(t$tests$asDF), 7L)   # BP, Honda, heteroskedasticity, Wooldridge (2 forms), Hausman, Mundlak
    t2 <- ptests(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), hetero = FALSE)
    expect_equal(nrow(t2$tests$asDF), 6L)
    cmp <- pcompare(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), method = "walhus", plot = FALSE)
    expect_equal(nrow(cmp$compare$asDF), 3L)
})

test_that("modified Wald statistic reproduces Stata xttest3 on the simulated unbalanced panel", {
    # Stata 19.5, xtreg y x1 x2, fe; xttest3 -> chi2 = 472.19 (its df shows 60 because it counts the
    # single-period unit, which contributes nothing; this module reports df = 59 units with T >= 2).
    d <- rd("sim_panel_unbalanced.csv")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    g <- pf_groupwise_het(p, "y", c("x1", "x2"))
    expect_equal(g$W, 472.19, tolerance = 0.01)
    expect_equal(g$df, 59)
    # ptests drops the single-period unit before every test (common sample): Stata xtreg + xttest3 on 603 rows gives 474.42
    gs <- pf_groupwise_het(pf_drop_singletons(p)$p, "y", c("x1", "x2"))
    expect_equal(gs$W, 474.42, tolerance = 1e-4)
    expect_equal(gs$df, 59)
})

test_that("first-difference Wooldridge test (xtserial form) matches Stata on the simulated unbalanced panel", {
    # Stata 19.5: first differences of y, x1, x2 (no constant, cluster firm), then the residuals on their lag
    # (no constant), test of the coefficient = -0.5 -> F(1, 58) = 0.37491, lagged coefficient -0.46817.
    d <- rd("sim_panel_unbalanced.csv")
    p <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    w <- pf_wooldridge_fd(p, "y", c("x1", "x2"))
    expect_equal(w$F, 0.37491, tolerance = 1e-4)
    expect_equal(w$df2, 58)
    expect_equal(w$rho, -0.46817, tolerance = 1e-4)
    expect_equal(w$pairs, 354)
})

test_that("first-difference Wooldridge test reproduces the published xtserial example (Drukker 2003)", {
    # The nlswork example in Drukker (2003, p. 170): F(1, 1472) = 88.485. The dataset is not in the
    # repository, so this is checked by the Stata do-file drukker_example.do; kept here as the reference value.
    skip("nlswork data not bundled; verified in Stata (drukker_example.do)")
})

test_that("Breusch-Pagan and Hausman use all 604 observations (Stata xttest0 612.78; hausman -67.00, absolute value 67.02)", {
    d <- rd("sim_panel_unbalanced.csv")
    p_all <- pf_prepare(d, c("y", "x1", "x2"), "firm", "year")
    b <- pf_bp_lm(p_all, "y", c("x1", "x2"), "individual")
    expect_equal(b$n, 604L)
    expect_equal(b$bp, 612.78, tolerance = 0.01)
    fe <- pf_estimate(p_all, "y", c("x1", "x2"), "unit", se = "classical")
    re <- pf_re(p_all, "y", c("x1", "x2"), se = "classical", method = "swar")
    h <- pf_hausman(fe, re, c("x1", "x2"))
    expect_false(h$pd)
    expect_equal(h$stat, 67.00, tolerance = 0.05)
    t <- ptests(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"))
    df <- t$tests$asDF
    # rows in table order: bp, honda, hetero, wooldridge, wooldridgeFD, hausman, mundlak
    expect_equal(df$stat[1], 612.78, tolerance = 0.01)
    expect_equal(df$stat[6], 67.02, tolerance = 0.01)
})
