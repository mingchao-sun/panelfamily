# The analyses as the jamovi user runs them: structure, options, notices and error messages.

test_that("panel structure of the balanced sample", {
    d <- rd("sim_panel.csv")
    r <- pdesc(data = d, unit = "firm", time = "year", vars = c("y", "x1"))
    s <- setNames(r$structure$asDF$value, r$structure$asDF$item)
    expect_equal(unname(s[1]), "60")   # units
    expect_true(any(r$structure$asDF$value == "Yes"))
    v <- r$variation$asDF
    expect_equal(v$n, c(720L, 720L))
    # between SD is the SD of unit means; within SD is the SD of x - unit mean + overall mean
    x <- d$x1
    um <- ave(x, d$firm)
    expect_equal(v$between[v$variable == "x1"], sd(tapply(x, d$firm, mean)), tolerance = 1e-12)
    expect_equal(v$within[v$variable == "x1"], sd(x - um + mean(x)), tolerance = 1e-12)
    expect_equal(v$sd[v$variable == "x1"], sd(x), tolerance = 1e-12)
})

test_that("panel structure of the unbalanced sample reports gaps and single-period units", {
    d <- rd("sim_panel_unbalanced.csv")
    r <- pdesc(data = d, unit = "firm", time = "year", vars = "y")
    s <- setNames(r$structure$asDF$value, r$structure$asDF$item)
    expect_true(any(r$structure$asDF$value == "No"))
    cnt <- as.vector(table(d$firm))
    span <- as.vector(tapply(d$year, d$firm, function(t) max(t) - min(t) + 1))
    gap_units <- sum(span > cnt)
    expect_gt(gap_units, 0)
    expect_equal(unname(s[["Units with gaps"]]), as.character(gap_units))
    expect_equal(unname(s[["Units observed in one period"]]), as.character(sum(cnt == 1)))
    expect_match(r$gaps$content, sprintf("%d unit", gap_units))
})

test_that("pooled OLS runs with every standard error option", {
    d <- rd("sim_panel.csv")
    for (se in c("classical", "HC0", "HC1", "HC2", "HC3", "clusterUnit", "clusterTime", "clusterTwoway")) {
        r <- call_pf(pooled, data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), se = se)
        tab <- r$coef$asDF
        expect_equal(tab$term, c("Intercept", "x1", "x2"), info = se)
        expect_true(all(is.finite(tab$se)), info = se)
        expect_equal(r$model$asDF$n, 720L, info = se)
    }
})

test_that("pooled OLS with time dummies hides their coefficients", {
    d <- rd("sim_panel.csv")
    r <- call_pf(pooled, data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), timeFE = TRUE)
    expect_equal(nrow(r$coef$asDF), 3L)
    # 12 periods give 11 dummies; the model row counts all estimated parameters: intercept, 2 regressors, 11 dummies
    expect_equal(r$model$asDF$k, 14L)
})

test_that("fixed effects: unit and two-way, with the F test", {
    d <- rd("sim_panel_unbalanced.csv")
    r1 <- call_pf(fe, data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), effects = "unit")
    expect_equal(r1$model$asDF$n, 603L)           # the single-period unit is dropped
    expect_equal(r1$ftest$asDF$df1, 58L)          # 59 units less one
    r2 <- call_pf(fe, data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), effects = "twoway")
    expect_true(all(is.finite(r2$coef$asDF$est)))
    expect_match(r2$ftest$asDF$test, "time effects")
})

test_that("fixed effects with weights and robust errors", {
    d <- rd("sim_panel.csv")
    d$w <- 1 + (d$x2^2)
    r <- call_pf(fe, data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), weights = "w", se = "HC1")
    expect_true(all(is.finite(r$coef$asDF$se)))
    r <- call_pf(fe, data = d, unit = "firm", time = "year", dep = "y", covs = "x1", se = "clusterTime")
    expect_true(is.finite(r$coef$asDF$se))
})

test_that("errors are reported clearly", {
    d <- rd("sim_panel.csv")
    dup <- rbind(d, d[1, ])
    expect_error(call_pf(pooled, data = dup, unit = "firm", time = "year", dep = "y", covs = "x1"), "more than one row in period")
    d2 <- d
    d2$const <- 1
    expect_error(call_pf(fe, data = d2, unit = "firm", time = "year", dep = "y", covs = "const"), "does not vary within")
    expect_error(call_pf(pooled, data = d, unit = "firm", time = "year", dep = "y", covs = c("y", "x1")), "cannot also be a regressor")
    d$w <- 1 + d$x2^2
    expect_error(call_pf(fe, data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"), weights = "w", effects = "twoway"),
                 "Weights are not supported")
    d3 <- d
    d3$w <- d3$x2
    d3$w[1] <- -1
    expect_error(call_pf(fe, data = d3, unit = "firm", time = "year", dep = "y", covs = "x1", weights = "w"), "must be positive")
})

test_that("missing values are dropped and counted", {
    d <- rd("sim_panel.csv")
    d$x1[c(3, 50)] <- NA
    r <- call_pf(pooled, data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"))
    expect_equal(r$model$asDF$n, 718L)
})

test_that("text unit and time identifiers give the same estimates as numeric ones", {
    d <- rd("sim_panel_unbalanced.csv")
    txt <- d
    txt$firm <- sprintf("F%02d", d$firm)
    txt$year <- paste0(d$year, "Q", 1)
    a <- call_pf(fe, data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"))
    b <- call_pf(fe, data = txt, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"))
    expect_equal(a$coef$asDF$est, b$coef$asDF$est, tolerance = 1e-10)
    expect_equal(a$model$asDF$n, b$model$asDF$n)
    q <- call_pf(pooled, data = txt, unit = "firm", time = "year", dep = "y", covs = "x1")
    expect_equal(q$model$asDF$n, 604L)
})
