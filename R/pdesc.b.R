# jamovi analysis class: panel structure and variation.

pdescClass <- R6::R6Class(
    "pdescClass",
    inherit = pdescBase,
    private = list(
        .init = function() {
            pf_tr_set(self)
            items <- c(units = xl("Units (N)"), periods = xl("Distinct periods"), first = xl("First period"),
                       last = xl("Last period"), obs = xl("Observations used"), minT = xl("Fewest periods per unit"),
                       maxT = xl("Most periods per unit"), meanT = xl("Average periods per unit"),
                       balanced = xl("Balanced panel"), cells = xl("Unit-period cells missing"),
                       gapUnits = xl("Units with gaps"), singleUnits = xl("Units observed in one period"),
                       dropped = xl("Rows dropped (missing values)"))
            for (k in names(items)) self$results$structure$addRow(rowKey = k, values = list(item = items[[k]]))
            for (v in self$options$vars) self$results$variation$addRow(rowKey = v, values = list(variable = v))
        },

        .run = function() {
            pf_tr_set(self)
            o <- self$options
            if (is.null(o$unit) || is.null(o$time)) return()
            p <- pf_prepare(self$data, o$vars, o$unit, o$time)
            s <- pf_structure(p)
            yn <- function(b) if (isTRUE(b)) xl("Yes") else xl("No")
            vals <- list(
                units = as.character(s$units), periods = as.character(s$periods),
                first = s$first, last = s$last, obs = pf_fmt_int(s$n),
                minT = as.character(s$minT), maxT = as.character(s$maxT), meanT = sprintf("%.2f", s$meanT),
                balanced = yn(s$balanced), cells = pf_fmt_int(s$cells_missing),
                gapUnits = as.character(s$gap_units), singleUnits = as.character(s$single_units),
                dropped = pf_fmt_int(s$dropped))
            for (k in names(vals)) self$results$structure$setRow(rowKey = k, values = list(value = vals[[k]]))

            if (length(o$vars)) {
                vv <- pf_variation(p, o$vars)
                for (i in seq_len(nrow(vv)))
                    self$results$variation$setRow(rowKey = vv$variable[i], values = list(
                        n = vv$n[i], mean = vv$mean[i], sd = vv$sd[i], between = vv$between[i],
                        within = vv$within[i], min = vv$min[i], max = vv$max[i]))
            }

            gp <- pf_gaps(p)
            gp <- gp[gp$missing > 0, , drop = FALSE]
            if (nrow(gp) == 0) {
                html <- xl("No unit has missing periods between its first and last period.")
            } else {
                shown <- utils::head(gp, 20)
                items <- sprintf("<li>%s: %d %s (%s to %s)</li>", pf_esc(shown$unit), shown$missing,
                                 xl("missing period(s)"), pf_esc(shown$first), pf_esc(shown$last))
                html <- paste0("<p>", sprintf(xl("%d unit(s) have missing periods. The first %d are listed:"), nrow(gp), nrow(shown)),
                               "</p><ul>", paste(items, collapse = ""), "</ul>")
            }
            self$results$gaps$setContent(html)

            items <- list()
            if (p$n_drop > 0)
                items <- c(items, list(pf_note(".dropped", sprintf(xl("%d row(s) with a missing value in the unit, time or analysis variables were left out."), p$n_drop), "warning")))
            if (!s$balanced)
                items <- c(items, list(pf_note(".unbalanced", xl("The panel is unbalanced. Fixed effects and random effects estimators use the available observations."))))
            if (s$single_units > 0)
                items <- c(items, list(pf_note(".single", sprintf(xl("%d unit(s) are observed in one period only. They contribute nothing to the unit effects."), s$single_units))))
            pf_notices(self, items)
        }
    )
)
