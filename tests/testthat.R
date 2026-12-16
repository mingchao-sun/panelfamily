# Runs the testthat suite of the module (from the module folder):  Rscript tests/testthat.R
library(testthat)
path <- if (dir.exists("tests/testthat")) "tests/testthat" else "testthat"
test_dir(path, filter = Sys.getenv("PF_FILTER", ""), stop_on_failure = TRUE, reporter = "summary")
