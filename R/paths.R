# Invoke the scripts with the repository as the working directory.
project <- normalizePath(".", mustWork = TRUE)
stopifnot(file.exists("R/paths.R"), dir.exists("source_data"))
external <- function(variable, create = FALSE) {
  path <- Sys.getenv(variable)
  if (!nzchar(path)) stop("Set ", variable, " to a private directory outside the repository.")
  if (create) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(path)) stop("Directory unavailable for ", variable)
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (startsWith(paste0(path, "/"), paste0(normalizePath(project, winslash = "/"), "/"))) {
    stop("Keep participant files and all generated outputs outside the repository.")
  }
  path
}
input <- external("CHAIN_INPUTS")
work <- external("CHAIN_OUTPUTS", TRUE)
if (identical(input, work)) stop("Use separate input and output directories.")
study_file <- file.path(input, "final_species_CHAIN_mortality_data_v3.RData")
output_dir <- function(name) {
  path <- file.path(work, name)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(path)) stop("Cannot create output directory.")
  path
}
