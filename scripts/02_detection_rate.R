# ==============================================================================
# Per-gene detection rate (fraction of cells with count > 0)
# per patient x treatment x timepoint, malignant cells only
# Output: results/CB_pseudobulk/perpatient_detrate/
# ==============================================================================

suppressMessages({
  library(SingleCellExperiment)
  library(Matrix)
  library(dplyr)
})

source("scripts/00_config.R")
patients   <- c("ZZ_P15","ZZ_P37","ZZ_P21","ZZ_P39")
timepoints <- c("2h","4h","24h","72h","144h")
# Labels match the pseudobulk metadata from script 01 (Patient "P15", Treatment "TSST1"),
# which scripts 05-07 use to pick the cognate (Direct) superantigen per patient
treatments <- c("PBS","SEA","SEB","TSST1")

all_rows <- list()

for (pat in patients) {
  cat("\n========", pat, "========\n")
  base    <- file.path(SCE_DIR, pat)
  sce     <- readRDS(file.path(base, "sce/CB_RNA.rds"))
  coldata <- readRDS(file.path(base, "coldata.rds"))
  colData(sce) <- coldata

  keep <- as.character(sce$Malignant) == "Malignant" &
          sce$doublet == FALSE &
          !is.na(sce$Time) & !is.na(sce$Treatment)
  sce  <- sce[, keep]
  cat("Malignant cells:", ncol(sce), "\n")

  sce$Treatment <- as.character(sce$Treatment)
  sce$Treatment[sce$Treatment %in% c("TSST","TSST-1")] <- "TSST1"
  sce <- sce[, sce$Treatment %in% treatments]
  sce$Time <- as.character(sce$Time)
  sce <- sce[, sce$Time %in% timepoints]

  cnt <- counts(sce)  # sparse matrix, all genes

  for (tg in treatments) {
    for (tp in timepoints) {
      idx <- which(sce$Treatment == tg & sce$Time == tp)
      if (length(idx) < 1) next

      sub <- cnt[, idx, drop=FALSE]
      n_cells <- length(idx)

      # Detection rate per gene: rowMeans(sub > 0)
      # For sparse matrix, faster to compute nnz per row
      det_vec <- Matrix::rowMeans(sub > 0)

      cat("  ", tg, tp, "n_cells=", n_cells,
          "genes=", length(det_vec), "\n")

      all_rows[[length(all_rows)+1]] <- data.frame(
        Patient   = sub("ZZ_", "", pat),
        Treatment = tg,
        Timepoint = tp,
        N_cells   = n_cells,
        Gene      = names(det_vec),
        DetRate   = as.numeric(det_vec),
        stringsAsFactors = FALSE
      )
    }
  }
  rm(sce, cnt); gc()
  cat("  Done:", pat, "\n")
}

cat("\nCombining all rows...\n")
det_full <- do.call(rbind, all_rows)
cat("Total rows:", nrow(det_full), "\n")
cat("Genes:", length(unique(det_full$Gene)), "\n")
cat("Patients:", paste(unique(det_full$Patient), collapse=", "), "\n")
cat("Treatments:", paste(unique(det_full$Treatment), collapse=", "), "\n")

# Save per-patient version
saveRDS(det_full,
        file.path(DET_DIR, "allgenes_detrate_perpatient.rds"))
cat("Saved: allgenes_detrate_perpatient.rds\n")

# Also save mean across patients
cat("Computing mean across patients...\n")
det_mean <- det_full %>%
  group_by(Gene, Treatment, Timepoint) %>%
  summarise(
    DetRate_mean = mean(DetRate, na.rm=TRUE),
    DetRate_sd   = sd(DetRate,   na.rm=TRUE),
    N_cells_mean = mean(N_cells, na.rm=TRUE),
    N_patients   = n(),
    .groups="drop"
  )
cat("Mean table rows:", nrow(det_mean), "\n")

saveRDS(det_mean,
        file.path(DET_DIR, "allgenes_detrate_mean.rds"))
cat("Saved: allgenes_detrate_mean.rds\n")

cat("\n===== ALL DONE =====\n")
