# jamovi analysis class: fixed effects (within estimator).

feClass <- R6::R6Class(
    "feClass",
    inherit = feBase,
    private = list(
        .init = function() {
            pf_tr_set(self)
            o <- self$options
            for (k in o$covs) self$results$coef$addRow(rowKey = k, values = list(term = k))
            pf_ci_titles(self$results$coef, o$ciWidth / 100)
        },

        .run = function() {
            pf_tr_set(self)
            o <- self$options
            if (is.null(o$dep) || is.null(o$unit) || is.null(o$time)) return()
            if (o$dep %in% o$covs) jmvcore::reject(xl("The dependent variable cannot also be a regressor."))
            if (!length(o$covs)) jmvcore::reject(xl("Select at least one regressor."))
            p <- pf_prepare(self$data, c(o$dep, o$covs), o$unit, o$time, o$weights)
            sg <- pf_drop_singletons(p)
            p <- sg$p
            method <- if (o$effects == "twoway") "twoway" else "unit"
            res <- pf_estimate(p, o$dep, o$covs, method, se = o$se, level = o$ciWidth / 100)
            st <- res$stats
            self$results$model$setRow(rowNo = 1, values = list(
                n = st$n, units = st$N, meanT = st$n / st$N, r2w = st$r2w, r2b = st$r2b, r2o = st$r2o,
                sigma = st$sigma, df = st$df))
            ft <- res$ftest
            if (!is.null(ft)) {
                lab <- if (method == "twoway") xl("Unit effects (given the time effects)") else xl("Unit effects")
                self$results$ftest$setRow(rowNo = 1, values = list(test = lab, F = ft$F, df1 = ft$df1, df2 = ft$df2, p = ft$p))
            }
            cf <- res$coef
            for (i in seq_len(nrow(cf)))
                self$results$coef$setRow(rowKey = cf$term[i], values = list(
                    est = cf$est[i], se = cf$se[i], t = cf$t[i], p = cf$p[i], lo = cf$lo[i], hi = cf$hi[i]))

            items <- list()
            if (p$n_drop > 0)
                items <- c(items, list(pf_note(".dropped", sprintf(xl("%d row(s) with a missing value were left out."), p$n_drop), "warning")))
            if (sg$dropped_units > 0)
                items <- c(items, list(pf_note(".singletons", sprintf(xl("%d unit(s) observed in one period were dropped (%d row(s)); they carry no information for the unit effects."), sg$dropped_units, sg$dropped_rows))))
            items <- c(items, list(pf_note(".absorbed", xl("The intercept is absorbed by the fixed effects and is not reported."))))
            if (!is.null(p$w))
                items <- c(items, list(pf_note(".weights", xl("Weighted within estimator: the weights are applied within each unit."))))
            cn <- pf_cluster_note(o$se, st$N, p$Tn)
            if (!is.null(cn)) items <- c(items, list(pf_note(".cluster", cn)))
            pf_notices(self, items)
        }
    )
)
