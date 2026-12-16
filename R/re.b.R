# jamovi analysis class: random effects (Swamy-Arora variance components and GLS).

reClass <- R6::R6Class(
    "reClass",
    inherit = reBase,
    private = list(
        .init = function() {
            pf_tr_set(self)
            o <- self$options
            for (k in c("Intercept", o$covs)) self$results$coef$addRow(rowKey = k, values = list(term = pf_term(k)))
            self$results$components$addRow(rowKey = "idios", values = list(item = xl("Idiosyncratic SD (σν)")))
            self$results$components$addRow(rowKey = "unit", values = list(item = xl("Unit effect SD (σμ)")))
            self$results$components$addRow(rowKey = "rho", values = list(item = xl("Share of variance from unit effects (ρ)")))
            self$results$components$addRow(rowKey = "thetaMin", values = list(item = xl("Smallest θ across units")))
            self$results$components$addRow(rowKey = "thetaMax", values = list(item = xl("Largest θ across units")))
            pf_ci_titles(self$results$coef, o$ciWidth / 100)
        },

        .run = function() {
            pf_tr_set(self)
            o <- self$options
            if (is.null(o$dep) || is.null(o$unit) || is.null(o$time)) return()
            if (o$dep %in% o$covs) jmvcore::reject(xl("The dependent variable cannot also be a regressor."))
            if (!length(o$covs)) jmvcore::reject(xl("Select at least one regressor."))
            p <- pf_prepare(self$data, c(o$dep, o$covs), o$unit, o$time, NULL)
            if (p$N < 2) pf_stop(xl("Random effects needs at least two units."))
            res <- pf_re(p, o$dep, o$covs, se = o$se, level = o$ciWidth / 100, method = o$method)
            st <- res$stats
            cp <- res$comps
            self$results$model$setRow(rowNo = 1, values = list(
                n = st$n, units = st$N, meanT = st$n / st$N, r2o = st$r2o,
                wald = st$wald, waldDf = st$wald_df, waldP = st$wald_p, sigma = st$sigma))
            self$results$components$setRow(rowKey = "idios", values = list(value = cp$idios_sd))
            self$results$components$setRow(rowKey = "unit", values = list(value = cp$unit_sd))
            self$results$components$setRow(rowKey = "rho", values = list(value = cp$rho))
            self$results$components$setRow(rowKey = "thetaMin", values = list(value = cp$theta_min))
            self$results$components$setRow(rowKey = "thetaMax", values = list(value = cp$theta_max))
            cf <- res$coef
            for (i in seq_len(nrow(cf)))
                self$results$coef$setRow(rowKey = cf$term[i], values = list(
                    est = cf$est[i], se = cf$se[i], t = cf$t[i], p = cf$p[i], lo = cf$lo[i], hi = cf$hi[i]))

            items <- list()
            if (p$n_drop > 0)
                items <- c(items, list(pf_note(".dropped", sprintf(xl("%d row(s) with a missing value were left out."), p$n_drop), "warning")))
            items <- c(items, list(pf_note(".method", if (o$method == "walhus") xl("Variance components by Wallace-Hussain (quadratic forms of the pooled OLS residuals).") else xl("Variance components by Swamy-Arora (within and between residuals)."))))
            items <- c(items, list(pf_note(".units1", xl("Units observed in one period are kept: they inform the between variation, which the random effects estimator uses."))))
            if (cp$floored)
                items <- c(items, list(pf_note(".floor", xl("The estimated unit-effect variance was negative and is set to zero, so the random effects estimator equals pooled OLS. Compare the Hausman and Mundlak tests with care."), "warning")))
            items <- c(items, list(pf_note(".wald", xl("The Wald test is the joint test that all slopes are zero; the statistic uses the chosen standard errors."))))
            cn <- pf_cluster_note(o$se, st$N, p$Tn)
            if (!is.null(cn)) items <- c(items, list(pf_note(".cluster", cn)))
            pf_notices(self, items)
        }
    )
)
