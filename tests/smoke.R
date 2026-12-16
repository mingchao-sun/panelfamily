# Headless run of the six analyses on the sample data and on the edge cases, in the environment jamovi gives the module
# (base R and jmvcore only). Run from the module root:  Rscript tests/smoke.R
# Exit status 0 when every expected result is produced and every expected error is raised.
suppressMessages(library(jmvcore))
for (f in c("R/00jmv.R", "R/common.R", list.files("R", "^engine_.*[.]R$", full.names = TRUE),
            list.files("R", "[.]h[.]R$", full.names = TRUE), list.files("R", "[.]b[.]R$", full.names = TRUE)))
    source(f)

bal <- read.csv("data/sim_panel.csv")
unb <- read.csv("data/sim_panel_unbalanced.csv")
bad <- 0
run <- function(label, fn, data, expect_error = FALSE, ...) {
    a <- list(...)
    fm <- formals(fn)
    for (n in setdiff(names(fm)[vapply(fm, function(z) identical(z, quote(expr = )), logical(1))], c("data", names(a))))
        a[n] <- list(NULL)
    t0 <- Sys.time()
    r <- tryCatch({ res <- do.call(fn, c(list(data = data), a)); invisible(capture.output(print(res))); "ok" },
                  error = function(e) paste("ERROR:", conditionMessage(e)))
    good <- if (expect_error) grepl("^ERROR", r) else r == "ok"
    cat(sprintf("%-50s %5.1fs  %s\n", label, as.numeric(difftime(Sys.time(), t0, units = "secs")),
                if (good) substr(r, 1, 70) else paste("UNEXPECTED:", r)))
    if (!good) bad <<- bad + 1
    invisible(NULL)
}
cov2 <- c("x1", "x2")

# ---- Panel Structure and Variation
run("pdesc balanced", pdesc, bal, unit = "firm", time = "year", vars = c("y", "x1"))
run("pdesc unbalanced with gaps", pdesc, unb, unit = "firm", time = "year", vars = "y")
run("pdesc text identifiers", pdesc, transform(unb, firm = sprintf("F%02d", firm)), unit = "firm", time = "year", vars = "y")

# ---- Pooled OLS
for (se in c("classical", "HC0", "HC1", "HC2", "HC3", "clusterUnit", "clusterTime", "clusterTwoway"))
    run(paste("pooled se", se), pooled, bal, unit = "firm", time = "year", dep = "y", covs = cov2, se = se)
run("pooled time effects", pooled, bal, unit = "firm", time = "year", dep = "y", covs = cov2, timeFE = TRUE)
run("pooled weights", pooled, transform(bal, w = 1 + x2^2), unit = "firm", time = "year", dep = "y", covs = cov2, weights = "w")
run("pooled missing values", pooled, transform(bal, x1 = ifelse(seq_len(nrow(bal)) %% 17 == 0, NA, x1)),
    unit = "firm", time = "year", dep = "y", covs = cov2)

# ---- Fixed Effects
run("fe unit", fe, unb, unit = "firm", time = "year", dep = "y", covs = cov2, effects = "unit")
run("fe two-way", fe, bal, unit = "firm", time = "year", dep = "y", covs = cov2, effects = "twoway")
run("fe cluster by time", fe, bal, unit = "firm", time = "year", dep = "y", covs = cov2, se = "clusterTime")
run("fe weights", fe, transform(bal, w = 1 + x2^2), unit = "firm", time = "year", dep = "y", covs = cov2, weights = "w")
run("fe two-way with weights (error)", fe, transform(bal, w = 1 + x2^2), TRUE, unit = "firm", time = "year", dep = "y",
    covs = cov2, weights = "w", effects = "twoway")
run("fe duplicate unit-period (error)", fe, rbind(bal, bal[1, ]), TRUE, unit = "firm", time = "year", dep = "y", covs = cov2)
run("fe time-invariant regressor (error)", fe, transform(bal, g = as.numeric(firm > 30)), TRUE,
    unit = "firm", time = "year", dep = "y", covs = "g")
run("fe dependent variable as regressor (error)", fe, bal, TRUE, unit = "firm", time = "year", dep = "y", covs = c("y", "x1"))

# ---- Random Effects
for (m in c("swar", "walhus")) for (se in c("classical", "HC1", "clusterUnit", "clusterTwoway"))
    run(paste("re", m, se), re, unb, unit = "firm", time = "year", dep = "y", covs = cov2, method = m, se = se)
run("re time-invariant regressor", re, transform(unb, g = as.numeric(firm > 30)), unit = "firm", time = "year", dep = "y",
    covs = c("x1", "g"))
run("re negative unit variance is floored", re, transform(bal, y = y + rnorm(nrow(bal), sd = 0.1)), unit = "firm",
    time = "year", dep = "y", covs = cov2)

# ---- Specification Tests
run("ptests defaults", ptests, unb, unit = "firm", time = "year", dep = "y", covs = cov2)
run("ptests two-way BP", ptests, bal, unit = "firm", time = "year", dep = "y", covs = cov2, bpEffect = "twoways")
run("ptests time BP, method walhus", ptests, bal, unit = "firm", time = "year", dep = "y", covs = cov2, bpEffect = "time", method = "walhus")
run("ptests all off", ptests, bal, unit = "firm", time = "year", dep = "y", covs = cov2, bp = FALSE, wooldridge = FALSE,
    hausman = FALSE, mundlak = FALSE, hetero = FALSE)
run("ptests time-invariant regressor (error)", ptests, transform(bal, g = as.numeric(firm > 30)), TRUE,
    unit = "firm", time = "year", dep = "y", covs = "g")
run("ptests no regressors (error)", ptests, bal, TRUE, unit = "firm", time = "year", dep = "y", covs = character(0))

# ---- Compare Panel Estimators
run("pcompare defaults", pcompare, unb, unit = "firm", time = "year", dep = "y", covs = cov2, plot = FALSE)
run("pcompare HC1 without plot", pcompare, bal, unit = "firm", time = "year", dep = "y", covs = cov2, se = "HC1", plot = FALSE)
run("pcompare walhus", pcompare, bal, unit = "firm", time = "year", dep = "y", covs = cov2, method = "walhus", plot = FALSE)
run("pcompare time-invariant regressor (error)", pcompare, transform(bal, g = as.numeric(firm > 30)), TRUE,
    unit = "firm", time = "year", dep = "y", covs = "g", plot = FALSE)

# ---- Missing identifiers
run("pooled without unit (no output, no error)", pooled, bal, unit = NULL, time = "year", dep = "y", covs = cov2)

# ---- Forest plot: render method called as jamovi calls it (no printing of images)
set.seed(1)
plot_ok <- tryCatch({
    a <- pcompareClass$new(options = pcompareOptions$new(unit = "firm", time = "year", dep = "y", covs = cov2,
                                                         se = "clusterUnit", ciWidth = 95, plot = TRUE), data = unb)
    a$init(); a$run()
    grDevices::pdf(NULL)
    ok <- a$.__enclos_env__$private$.plotForest(image = list(state = a$results$forest$state))
    grDevices::dev.off()
    isTRUE(ok)
}, error = function(e) { cat("plot error:", conditionMessage(e), "\n"); FALSE })
cat(sprintf("%-50s %s\n", "pcompare forest plot renders", if (plot_ok) "ok" else "UNEXPECTED"))
if (!plot_ok) bad <- bad + 1

cat(sprintf("\n%d unexpected result(s)\n", bad))
quit(status = if (bad == 0) 0 else 1)
