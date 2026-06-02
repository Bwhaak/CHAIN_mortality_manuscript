## Shared paths for CHAIN mortality analyses
## Set CHAIN_PROJECT_DIR if running from outside the repository root.

chain_root <- Sys.getenv("CHAIN_PROJECT_DIR", unset = getwd())

data_dir      <- file.path(chain_root, "data")
rdata_dir     <- file.path(data_dir, "rdata")
metadata_dir  <- file.path(data_dir, "metadata")
biomarker_dir <- file.path(data_dir, "biomarkers")

outputs_dir <- file.path(chain_root, "outputs")
figures_dir <- file.path(outputs_dir, "figures")
tables_dir  <- file.path(outputs_dir, "tables")
models_dir  <- file.path(outputs_dir, "model_results")

invisible(lapply(c(outputs_dir, figures_dir, tables_dir, models_dir), dir.create,
                 recursive = TRUE, showWarnings = FALSE))
