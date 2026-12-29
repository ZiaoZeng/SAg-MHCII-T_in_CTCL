#!/usr/bin/env Rscript
# ============================================================================
# Paths. Edit the defaults below, or set the matching environment variables,
# so that they point at your copy of the data.
#
#   CTCL_DATA_DIR   per-patient SingleCellExperiment directories
#   CTCL_DONOR_DIR  per-donor SingleCellExperiment directories
#   CTCL_PB_DIR     pseudobulk DESeq2 results
#   CTCL_OUT_DIR    where figures are written
#   CTCL_LIBPATH    optional extra R library path
# ============================================================================

if (!exists("SCRIPT_DIR")) SCRIPT_DIR <- getwd()

DATA_DIR  <- Sys.getenv("CTCL_DATA_DIR",  file.path(SCRIPT_DIR, "data", "multisce"))
DONOR_DIR <- Sys.getenv("CTCL_DONOR_DIR", file.path(SCRIPT_DIR, "data", "multisce_donor"))
PB_DIR    <- Sys.getenv("CTCL_PB_DIR",    file.path(SCRIPT_DIR, "data", "pseudobulk"))
OUT_DIR   <- Sys.getenv("CTCL_OUT_DIR",   file.path(SCRIPT_DIR, "figures"))

local({
  lp <- Sys.getenv("CTCL_LIBPATH")
  if (nzchar(lp) && dir.exists(lp)) .libPaths(lp)
})

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
