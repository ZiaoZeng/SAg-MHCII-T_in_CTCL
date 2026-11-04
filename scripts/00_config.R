# ==============================================================================
# Shared paths for all scripts.
# Run every script from the repository root, e.g.  Rscript scripts/01_pseudobulk_DESeq2.R
# Edit the paths below if your data live elsewhere.
# ==============================================================================

# Input: per-patient SingleCellExperiment objects (see data/README.md)
#   data/sce/<patient>/sce/CB_RNA.rds
#   data/sce/<patient>/sce/CB_ADT.rds
#   data/sce/<patient>/coldata.rds
SCE_DIR <- "data/sce"

# Output: pseudobulk matrix, DESeq2 results and detection-rate tables
PB_DIR  <- "results/CB_pseudobulk"
DET_DIR <- file.path(PB_DIR, "perpatient_detrate")

# Output: figures
FIG_DIR <- "results/figures"

for (d in c(PB_DIR, DET_DIR, FIG_DIR))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
