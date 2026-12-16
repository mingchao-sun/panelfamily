# Loads the module code from R/ (the .h.R files are written by jmvtools::prepare).
library(testthat)
suppressMessages({library(jmvcore); library(R6)})
root <- normalizePath(file.path(test_path(), "..", ".."))
datafile <- function(f) file.path(root, "data", f)
for (f in c(file.path(root, "R", "00jmv.R"), file.path(root, "R", "common.R"),
            list.files(file.path(root, "R"), "^engine_.*[.]R$", full.names = TRUE),
            list.files(file.path(root, "R"), "[.]h[.]R$", full.names = TRUE),
            list.files(file.path(root, "R"), "[.]b[.]R$", full.names = TRUE)))
    if (file.exists(f)) source(f)

# Reads a sample data set; the unit and time columns stay numeric.
rd <- function(f) read.csv(datafile(f))

# Calls an analysis as jamovi does: options that are not set are NULL (the generated functions have no defaults
# for variable options).
call_pf <- function(f, ...) {
    a <- list(...)
    if (!"weights" %in% names(a)) a["weights"] <- list(NULL)
    do.call(f, a)
}
