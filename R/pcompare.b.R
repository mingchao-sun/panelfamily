# jamovi analysis class: pooled OLS, fixed effects and random effects side by side, with a forest plot.

pcompareClass <- R6::R6Class(
    "pcompareClass",
    inherit = pcompareBase,
    private = list(
        .init = function() {
            pf_tr_set(self)
            o <- self$options
            self$results$fit$addRow(rowKey = "pooled", values = list(model = xl("Pooled OLS")))
            self$results$fit$addRow(rowKey = "fe", values = list(model = xl("Fixed effects (unit)")))
            self$results$fit$addRow(rowKey = "re", values = list(model = xl("Random effects")))
            cmp <- self$results$compare
            for (k in c("Intercept", o$covs)) cmp$addRow(rowKey = k, values = list(term = pf_term(k)))
            for (cn in c("pEst", "pSe")) cmp$getColumn(cn)$setSuperTitle(xl("Pooled OLS"))
            for (cn in c("fEst", "fSe")) cmp$getColumn(cn)$setSuperTitle(xl("Fixed effects"))
            for (cn in c("rEst", "rSe")) cmp$getColumn(cn)$setSuperTitle(xl("Random effects"))
        },

        .run = function() {
            pf_tr_set(self)
            o <- self$options
            if (is.null(o$dep) || is.null(o$unit) || is.null(o$time)) return()
            if (o$dep %in% o$covs) jmvcore::reject(xl("The dependent variable cannot also be a regressor."))
            if (!length(o$covs)) jmvcore::reject(xl("Select at least one regressor."))
            p <- pf_prepare(self$data, c(o$dep, o$covs), o$unit, o$time, NULL)
            sg <- pf_drop_singletons(p)
            p <- sg$p
            if (p$N < 2) pf_stop(xl("The comparison needs at least two units."))
            pf_check_within(p, o$covs)
            level <- o$ciWidth / 100
            pl <- pf_estimate(p, o$dep, o$covs, "pooled", se = o$se, level = level)
            fe <- pf_estimate(p, o$dep, o$covs, "unit", se = o$se, level = level)
            re <- pf_re(p, o$dep, o$covs, se = o$se, level = level, method = o$method)

            self$results$fit$setRow(rowKey = "pooled", values = list(
                n = pl$stats$n, units = pl$stats$N, r2 = pl$stats$r2, sigma = pl$stats$sigma))
            self$results$fit$setRow(rowKey = "fe", values = list(
                n = fe$stats$n, units = fe$stats$N, r2 = fe$stats$r2w, sigma = fe$stats$sigma))
            self$results$fit$setRow(rowKey = "re", values = list(
                n = re$stats$n, units = re$stats$N, r2 = re$stats$r2o, sigma = re$stats$sigma))

            # Terms in the order of the table; the intercept exists only in pooled OLS and random effects.
            terms <- c("Intercept", o$covs)
            val <- function(res, t, col) {
                i <- match(t, res$coef$term)
                if (is.na(i)) NA_real_ else res$coef[[col]][i]
            }
            for (t in terms) {
                vals <- list(
                    pEst = val(pl, t, "est"), pSe = val(pl, t, "se"),
                    rEst = val(re, t, "est"), rSe = val(re, t, "se"))
                # The fixed effects model has no intercept: leave those cells unset so they show blank, not NaN.
                if (t != "Intercept") vals <- c(vals, list(fEst = val(fe, t, "est"), fSe = val(fe, t, "se")))
                self$results$compare$setRow(rowKey = t, values = vals)
            }

            fr <- pf_estimate(p, o$dep, o$covs, "unit", se = "classical")
            rr <- pf_re(p, o$dep, o$covs, se = "classical", method = o$method)
            h <- pf_hausman(fr, rr, o$covs)

            items <- list()
            if (p$n_drop > 0)
                items <- c(items, list(pf_note(".dropped", sprintf(xl("%d row(s) with a missing value were left out."), p$n_drop), "warning")))
            if (sg$dropped_units > 0)
                items <- c(items, list(pf_note(".singletons", sprintf(xl("%d unit(s) observed in one period were dropped (%d row(s)) so that all models use the same sample."), sg$dropped_units, sg$dropped_rows))))
            items <- c(items, list(pf_note(".r2", xl("R²: overall for pooled OLS and random effects, within for fixed effects."))))
            items <- c(items, list(pf_note(".intercept", xl("The fixed effects model does not report an intercept (it is absorbed by the unit effects)."))))
            hs <- if (h$pd) sprintf(xl("Hausman test (classical covariances): χ² = %.2f, df = %d, p = %s."), h$stat, h$df, format.pval(h$p, digits = 3))
                  else sprintf(xl("Hausman test (classical covariances): |χ²| = %.2f, df = %d, p = %s. The difference of the covariance matrices is not positive definite, so read this result with care."), h$stat, h$df, format.pval(h$p, digits = 3))
            items <- c(items, list(pf_note(".hausman", hs, if (h$pd) "info" else "warning")))
            cn <- pf_cluster_note(o$se, pl$stats$N, p$Tn)
            if (!is.null(cn)) items <- c(items, list(pf_note(".cluster", cn)))
            pf_notices(self, items)

            if (isTRUE(o$plot)) {
                d <- rbind(
                    data.frame(model = xl("Pooled OLS"), pl$coef, stringsAsFactors = FALSE),
                    data.frame(model = xl("Fixed effects"), fe$coef, stringsAsFactors = FALSE),
                    data.frame(model = xl("Random effects"), re$coef, stringsAsFactors = FALSE))
                d <- d[d$term != "Intercept", , drop = FALSE]
                self$results$forest$setState(list(d = d, level = o$ciWidth))
            }
        },

        .plotForest = function(image, ...) {
            pf_tr_set(self)
            st <- image$state
            if (is.null(st)) return(FALSE)
            d <- st$d
            if (!nrow(d)) return(FALSE)
            terms <- unique(d$term)
            models <- unique(d$model)
            off <- seq(0.22, -0.22, length.out = length(models))
            ypos <- rev(seq_along(terms))
            rng <- range(c(d$lo, d$hi, 0), na.rm = TRUE)
            pad <- 0.05 * diff(rng)
            op <- graphics::par(mar = c(4.5, 9, 3, 1))
            on.exit(graphics::par(op))
            graphics::plot(NA, xlim = rng + c(-pad, pad), ylim = c(0.5, length(terms) + 0.5),
                           xlab = xl("Coefficient"), ylab = "", yaxt = "n", bty = "l",
                           main = sprintf(xl("Coefficients with %s%% confidence intervals"), format(st$level)))
            graphics::axis(2, at = ypos, labels = terms, las = 1)
            graphics::abline(v = 0, col = "grey60", lty = 2)
            cols <- c("#1b6ca8", "#c8553d", "#2a9d8f")
            for (j in seq_along(models)) {
                dm <- d[d$model == models[j], ]
                y <- ypos[match(dm$term, terms)] + off[j]
                graphics::segments(dm$lo, y, dm$hi, y, col = cols[j], lwd = 2)
                graphics::points(dm$est, y, pch = 19, col = cols[j])
            }
            graphics::legend("bottomright", legend = models, col = cols[seq_along(models)], pch = 19, bty = "n", cex = 0.85)
            TRUE
        }
    )
)
