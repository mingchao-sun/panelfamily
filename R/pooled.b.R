# jamovi analysis class: pooled OLS.

pooledClass <- R6::R6Class(
    "pooledClass",
    inherit = pooledBase,
    private = list(
        .init = function() {
            pf_tr_set(self)
            o <- self$options
            for (k in c("Intercept", o$covs)) self$results$coef$addRow(rowKey = k, values = list(term = pf_term(k)))
            pf_ci_titles(self$results$coef, o$ciWidth / 100)
        },

        .run = function() {
            pf_tr_set(self)
            o <- self$options
            if (is.null(o$dep) || is.null(o$unit) || is.null(o$time)) return()
            if (o$dep %in% o$covs) jmvcore::reject(xl("The dependent variable cannot also be a regressor."))
            p <- pf_prepare(self$data, c(o$dep, o$covs), o$unit, o$time, o$weights)
            res <- pf_estimate(p, o$dep, o$covs, "pooled", timeFE = o$timeFE, se = o$se, level = o$ciWidth / 100)
            st <- res$stats
            self$results$model$setRow(rowNo = 1, values = list(
                n = st$n, units = st$N, k = st$k, r2 = st$r2, adjr2 = st$adjr2, sigma = st$sigma))
            cf <- res$coef
            for (i in seq_len(nrow(cf)))
                self$results$coef$setRow(rowKey = cf$term[i], values = list(
                    est = cf$est[i], se = cf$se[i], t = cf$t[i], p = cf$p[i], lo = cf$lo[i], hi = cf$hi[i]))

            items <- list()
            if (p$n_drop > 0)
                items <- c(items, list(pf_note(".dropped", sprintf(xl("%d row(s) with a missing value were left out."), p$n_drop), "warning")))
            if (!is.null(p$w))
                items <- c(items, list(pf_note(".weights", xl("Weighted least squares: the weights multiply each squared residual."))))
            if (o$timeFE && res$nTime > 0)
                items <- c(items, list(pf_note(".timefe", sprintf(xl("Time fixed effects are included (%d dummies); their coefficients are not shown."), res$nTime))))
            cn <- pf_cluster_note(o$se, st$N, p$Tn)
            if (!is.null(cn)) items <- c(items, list(pf_note(".cluster", cn)))
            pf_notices(self, items)
        }
    )
)
