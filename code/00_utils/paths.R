# Locate the data root (see docs/DATA.md).
#   Sys.setenv(EPIPRIME_ROOT = "/path/to/EpiLineagePriming_data")
# If unset, the working directory is used. Source this at the top of a script:
#   source(file.path("code", "00_utils", "paths.R"))
ROOT <- Sys.getenv("EPIPRIME_ROOT", getwd())
p <- function(...) file.path(ROOT, ...)
