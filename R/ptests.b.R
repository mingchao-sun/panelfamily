# jamovi analysis class: specification tests for the panel models.

ptestsClass <- R6::R6Class(
    "ptestsClass",
    inherit = ptestsBase,
    private = list(
        .init = function() {
            pf_tr_set(self)
            o <- self$options
            tb <- self$results$tests
            if (o$bp) {
                lab <- switch(o$bpEffect, time = xl("Breusch-Pagan LM test: period effects (χ²)"), twoways = xl("Breusch-Pagan LM test: unit and period effects (χ²)"), xl("Breusch-Pagan LM test: unit effects (χ²)"))
                tb$addRow(rowKey = "bp", values = list(test = lab))
                lab2 <- switch(o$bpEffect, time = xl("Honda test: period effects (z, one-sided)"), twoways = xl("Honda test: unit and period effects (z, one-sided)"), xl("Honda test: unit effects (z, one-sided)"))
                tb$addRow(rowKey = "honda", values = list(test = lab2))
            }
            if (o$hetero) tb$addRow(rowKey = "hetero", values = list(test = xl("Groupwise heteroskedasticity, modified Wald (χ²)")))
            if (o$wooldridge) {
                tb$addRow(rowKey = "wooldridge", values = list(test = xl("Wooldridge test, within residuals (F)")))
                tb$addRow(rowKey = "wooldridgeFD", values = list(test = xl("Wooldridge test, first-difference residuals as in xtserial (F)")))
            }
            if (o$hausman) tb$addRow(rowKey = "hausman", values = list(test = xl("Hausman test, classical covariances (χ²)")))
            if (o$mundlak) {
                tb$addRow(rowKey = "mundlak", values = list(test = xl("Mundlak robust Hausman test, clustered by unit (χ²)")))
                for (k in o$covs) self$results$gammas$addRow(rowKey = paste0("mean_", k), values = list(term = paste0("mean of ", k)))
            }
        },

        .run = function() {
            pf_tr_set(self)
            o <- self$options
            if (is.null(o$dep) || is.null(o$unit) || is.null(o$time)) return()
            if (o$dep %in% o$covs) jmvcore::reject(xl("The dependent variable cannot also be a regressor."))
            if (!length(o$covs)) jmvcore::reject(xl("Select at least one regressor."))
            p_all <- pf_prepare(self$data, c(o$dep, o$covs), o$unit, o$time, NULL)
            sg <- pf_drop_singletons(p_all)
            p <- sg$p
            if (p$N < 2) pf_stop(xl("The tests need at least two units."))
            pf_check_within(p, o$covs)
            items <- list()
            if (p$n_drop > 0)
                items <- c(items, list(pf_note(".dropped", sprintf(xl("%d row(s) with a missing value were left out."), p$n_drop), "warning")))
            if (sg$dropped_units > 0)
                items <- c(items, list(pf_note(".singletons", sprintf(xl("%d unit(s) observed in one period were dropped (%d row(s)) so that the heteroskedasticity, Wooldridge and Mundlak tests use the same sample. The Breusch-Pagan and Hausman tests use all observations."), sg$dropped_units, sg$dropped_rows))))

            tb <- self$results$tests
            if (o$bp) {
                b <- pf_bp_lm(p_all, o$dep, o$covs, o$bpEffect)
                tb$setRow(rowKey = "bp", values = list(stat = b$bp, df = "1", p = b$bp_p))
                tb$setRow(rowKey = "honda", values = list(stat = b$LM, df = "", p = b$honda_p))
                items <- c(items, list(pf_note(".bp", sprintf(xl("The LM tests use the pooled OLS residuals of %d observations in %d groups."), b$n, b$groups))))
            }
            if (o$hetero) {
                g <- pf_groupwise_het(p, o$dep, o$covs)
                tb$setRow(rowKey = "hetero", values = list(stat = g$W, df = as.character(g$df), p = g$p))
                items <- c(items, list(pf_note(".hetero", xl("Modified Wald test (Greene, 2000, as in Stata xttest3): H0 is one error variance for all units. With few periods per unit it tends to reject too often, so read a rejection with care."))))
            }
            if (o$wooldridge) {
                w <- pf_wooldridge(p, o$dep, o$covs)
                tb$setRow(rowKey = "wooldridge", values = list(stat = w$F, df = sprintf("1, %d", w$df2), p = w$p))
                items <- c(items, list(pf_note(".wool", sprintf(xl("Serial correlation: estimated first-order coefficient %.3f against %.3f under the null (%d consecutive pairs)."), w$rho, w$rho0, w$pairs))))
                wd <- pf_wooldridge_fd(p, o$dep, o$covs)
                tb$setRow(rowKey = "wooldridgeFD", values = list(stat = wd$F, df = sprintf("1, %d", wd$df2), p = wd$p))
                items <- c(items, list(pf_note(".woolFD", sprintf(xl("First-difference form (as Stata xtserial, Drukker 2003): estimated coefficient %.3f against -0.5 under the null (%d consecutive pairs). The within form above uses the within residuals and the null -1/(T-1); the two statistics are different tests of the same hypothesis and need not agree."), wd$rho, wd$pairs))))
            }
            if (o$hausman || o$mundlak) {
                if (o$hausman) {
                    fe <- pf_estimate(p_all, o$dep, o$covs, "unit", se = "classical")
                    re <- pf_re(p_all, o$dep, o$covs, se = "classical", method = o$method)
                    h <- pf_hausman(fe, re, o$covs)
                    tb$setRow(rowKey = "hausman", values = list(stat = h$stat, df = as.character(h$df), p = h$p))
                    if (!h$pd)
                        items <- c(items, list(pf_note(".hausman", xl("The difference of the covariance matrices of the fixed and random effects estimators is not positive definite, so the statistic uses its absolute value (as in plm). Read it with care and rely on the Mundlak test."), "warning")))
                }
                if (o$mundlak) {
                    m <- pf_mundlak(p, o$dep, o$covs)
                    tb$setRow(rowKey = "mundlak", values = list(stat = m$W, df = as.character(m$df), p = m$p))
                    for (i in seq_len(nrow(m$gamma)))
                        self$results$gammas$setRow(rowKey = paste0("mean_", m$gamma$term[i]), values = list(
                            est = m$gamma$est[i], se = m$gamma$se[i]))
                    items <- c(items, list(pf_note(".mundlak", xl("H0: the random effects estimator is consistent. The test is robust to heteroskedasticity and serial correlation; it rejects when the unit means of the regressors have non-zero coefficients."))))
                }
            }
            pf_notices(self, items)
        }
    )
)
