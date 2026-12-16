# Helpers shared by the panelfamily analyses.

# Translator for the interface text. Each analysis stores one before any text is built (pf_tr_set(self)).
# Without one, the text stays English.
.pf_i18n <- new.env()
pf_tr_set <- function(self) {
    .pf_i18n$f <- function(text) tryCatch(self$options$translate(text), error = function(e) text)
    invisible(NULL)
}
xl <- function(text) {
    f <- .pf_i18n$f
    if (is.null(f)) text else f(text)
}

# Stops the analysis and shows the message to the user.
pf_stop <- function(text) jmvcore::reject(text)

# Notices at the top of the results, as in tsfamily.
pf_note <- function(name, text, type = "info") list(name = name, text = text, type = type)

pf_notices <- function(self, items) {
    for (it in rev(items)) {
        ty <- if (identical(it$type, "warning")) jmvcore::NoticeType$WARNING else jmvcore::NoticeType$INFO
        self$results$insert(1, jmvcore::Notice$new(self$options, name = it$name, type = ty, content = it$text))
    }
    invisible(NULL)
}

# Super-title "95% Confidence Interval" over the two interval columns.
pf_ci_titles <- function(tbl, level) {
    for (cn in c("lo", "hi")) tbl$getColumn(cn)$setSuperTitle(sprintf(xl("%s%% Confidence Interval"), format(100 * level)))
    invisible(NULL)
}

# Names shown for the regression terms; the English names stay the keys inside the analyses.
pf_term <- function(x) {
    if (identical(x, "Intercept")) xl("Intercept") else x
}

# Format for the numbers of the result tables.
pf_fmt_int <- function(x) format(as.integer(x), big.mark = ",", trim = TRUE)

# Escapes text placed in HTML results.
pf_esc <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x
}

# Text of the clustering note used by the estimators.
pf_cluster_note <- function(se, N, Tn) {
    if (se == "clusterUnit") return(sprintf(xl("Standard errors are clustered by unit (%d clusters); t tests use %d degrees of freedom."), N, N - 1))
    if (se == "clusterTime") return(sprintf(xl("Standard errors are clustered by period (%d clusters); t tests use %d degrees of freedom."), Tn, Tn - 1))
    if (se == "clusterTwoway") return(sprintf(xl("Standard errors are two-way clustered by unit and period; t tests use %d degrees of freedom (the smaller number of clusters, less one)."), min(N, Tn) - 1))
    NULL
}
