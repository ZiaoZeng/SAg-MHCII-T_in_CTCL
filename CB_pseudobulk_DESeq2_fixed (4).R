#!/usr/bin/env Rscript
# ==============================================================================
# Pseudobulk DESeq2 — CB_RNA.rds
# FIXED: rownames (gene symbols) now correctly preserved in pseudobulk matrix
# All models, all comparisons
# Output: /mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2/CB_pseudobulk/
# ==============================================================================

suppressMessages({
  library(SingleCellExperiment)
  library(DESeq2)
  library(apeglm)
  library(Matrix)
  library(dplyr)
})

OUTDIR <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2/CB_pseudobulk"
for (d in c("Direct_vs_PBS", "Indirect_vs_PBS", "Direct_vs_Indirect",
            "Early_combined", "Time_covariate"))
  dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)

patient_config <- list(
  ZZ_P15 = list(direct = "SEA",    data_dir = "/mnt/data/zz/multisce/ZZ_P15"),
  ZZ_P37 = list(direct = "SEA",    data_dir = "/mnt/data/zz/multisce/ZZ_P37"),
  ZZ_P21 = list(direct = "TSST-1", data_dir = "/mnt/data/zz/multisce/ZZ_P21"),
  ZZ_P39 = list(direct = "TSST-1", data_dir = "/mnt/data/zz/multisce/ZZ_P39")
)

timepoints <- c("2h", "4h", "24h", "72h", "144h")
treatments <- c("PBS", "SEA", "SEB", "TSST-1")

# ==============================================================================
# 1. Build pseudobulk matrix from CB_RNA.rds
# ==============================================================================

cat("=== Building pseudobulk matrix ===\n")

pb_list <- list()
smeta   <- NULL
gene_names <- NULL   # ← will capture rownames from first patient

for (pid in names(patient_config)) {
  cfg     <- patient_config[[pid]]
  patient <- sub("ZZ_", "", pid)
  cat("  Loading", pid, "...\n")

  sce     <- readRDS(file.path(cfg$data_dir, "sce", "CB_RNA.rds"))
  coldata <- readRDS(file.path(cfg$data_dir, "coldata.rds"))
  colData(sce) <- coldata

  keep <- as.character(colData(sce)$Malignant) == "Malignant" &
          colData(sce)$doublet == FALSE
  sce  <- sce[, keep]

  trt <- as.character(colData(sce)$Treatment)
  trt[trt == "TSST"] <- "TSST-1"
  colData(sce)$Treatment <- trt

  meta <- as.data.frame(colData(sce))
  raw  <- counts(sce)

  # Capture gene names from first patient (all patients have same genes)
  if (is.null(gene_names)) {
    gene_names <- rownames(raw)
    cat("  Gene names captured:", length(gene_names), "genes\n")
  }

  for (tr in treatments) {
    tr_label <- gsub("-", "", tr)
    group    <- ifelse(tr == "PBS", "PBS",
                       ifelse(tr == cfg$direct, "Direct",
                              ifelse(tr == "SEB", "Indirect", "Exclude")))

    for (tp in timepoints) {
      col  <- paste0(patient, "_", tr_label, "_", tp)
      idx  <- which(meta$Treatment == tr & meta$Time == tp)
      pb_list[[col]] <- as.integer(round(
        if (length(idx) == 0) rep(0, nrow(raw))
        else Matrix::rowSums(raw[, idx, drop = FALSE])
      ))
      smeta <- rbind(smeta, data.frame(
        sample    = col,
        patient   = patient,
        treatment = tr_label,
        timepoint = tp,
        group     = group,
        n_cells   = length(idx),
        row.names = col,
        stringsAsFactors = FALSE
      ))
    }
  }
  rm(sce, raw); gc()
}

# FIXED: build matrix then assign gene names as rownames
mat <- as.data.frame(pb_list, check.names = FALSE)
rownames(mat) <- gene_names   # ← THE FIX

cat("Matrix:", nrow(mat), "genes x", ncol(mat), "samples\n")
cat("First 5 rownames:", paste(head(rownames(mat), 5), collapse = ", "), "\n")  # sanity check

saveRDS(mat,     file.path(OUTDIR, "CB_pseudobulk_matrix.rds"))
write.csv(smeta, file.path(OUTDIR, "CB_pseudobulk_metadata.csv"), quote = FALSE)

mat_f <- mat[rowSums(mat > 0) >= 3, ]
cat("After pre-filter:", nrow(mat_f), "genes\n")

# ==============================================================================
# 2. DESeq2 + lfcShrink helper
# ==============================================================================

run_deseq2 <- function(cm, md, test, ref, outpath, extra_cov = NULL) {
  # Exclude zero-cell samples
  md   <- md[md$n_cells > 0, ]
  keep <- rownames(md)[md$group %in% c(test, ref)]
  md   <- md[keep, ]
  cm   <- as.matrix(cm[, keep])
  storage.mode(cm) <- "integer"
  cm <- cm[rowSums(cm >= 10) >= 3, ]

  if (sum(md$group == test) < 2 | sum(md$group == ref) < 2) {
    cat("    SKIP: not enough samples\n"); return(invisible(NULL))
  }

  cd <- data.frame(
    group   = factor(md$group, levels = c(ref, test)),
    patient = factor(md$patient),
    row.names = rownames(md)
  )
  if ("time" %in% extra_cov)
    cd$time <- factor(md$timepoint, levels = timepoints)

  design <- as.formula(paste("~", paste(c("patient", extra_cov, "group"),
                                        collapse = " + ")))
  dds  <- DESeqDataSetFromMatrix(cm, cd, design)
  dds  <- DESeq(dds, quiet = TRUE)
  coef <- resultsNames(dds)[length(resultsNames(dds))]
  res  <- lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)

  out      <- as.data.frame(res)
  out$gene <- rownames(out)
  out      <- out[order(out$padj, na.last = TRUE), ]

  n_up   <- sum(out$padj < 0.05 & out$log2FoldChange >  1 & out$baseMean > 20, na.rm = TRUE)
  n_down <- sum(out$padj < 0.05 & out$log2FoldChange < -1 & out$baseMean > 20, na.rm = TRUE)
  cat(sprintf("    Up: %d  Down: %d\n", n_up, n_down))

  write.csv(out, outpath, row.names = FALSE, quote = FALSE)
}

# ==============================================================================
# 3. Model A — per timepoint
# ==============================================================================

cat("\n=== Model A: per timepoint ===\n")
for (tp in timepoints) {
  mt <- smeta[smeta$timepoint == tp, ]
  for (comp in c("Direct", "Indirect")) {
    key <- paste0(comp, "_vs_PBS_", tp)
    cat(" ", key, "\n")
    run_deseq2(mat_f, mt, comp, "PBS",
               file.path(OUTDIR, paste0(comp, "_vs_PBS"), paste0(key, ".csv")))
  }
}

# ==============================================================================
# 4. Model B — Early combined (2h + 4h)
# ==============================================================================

cat("\n=== Model B: Early combined (2h+4h) ===\n")
mt_early <- smeta[smeta$timepoint %in% c("2h", "4h"), ]
for (comp in c("Direct", "Indirect")) {
  key <- paste0(comp, "_vs_PBS_Early")
  cat(" ", key, "\n")
  run_deseq2(mat_f, mt_early, comp, "PBS",
             file.path(OUTDIR, "Early_combined", paste0(key, ".csv")))
}

# ==============================================================================
# 5. Model C — all timepoints, Time as covariate
# ==============================================================================

cat("\n=== Model C: all timepoints, Time as covariate ===\n")
for (comp in c("Direct", "Indirect")) {
  key <- paste0(comp, "_vs_PBS_allTP")
  cat(" ", key, "\n")
  run_deseq2(mat_f, smeta, comp, "PBS",
             file.path(OUTDIR, "Time_covariate", paste0(key, ".csv")),
             extra_cov = "time")
}

# ==============================================================================
# 6. Model D — Direct vs Indirect per timepoint
# ==============================================================================

cat("\n=== Model D: Direct vs Indirect per timepoint ===\n")
for (tp in timepoints) {
  mt  <- smeta[smeta$timepoint == tp, ]
  key <- paste0("Direct_vs_Indirect_", tp)
  cat(" ", key, "\n")
  run_deseq2(mat_f, mt, "Direct", "Indirect",
             file.path(OUTDIR, "Direct_vs_Indirect", paste0(key, ".csv")))
}

cat("\n=== ALL DONE ===\n")
cat("Output:", OUTDIR, "\n")
