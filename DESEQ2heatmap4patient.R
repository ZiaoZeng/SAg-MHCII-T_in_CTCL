#!/usr/bin/env Rscript
# ==============================================================================
# HEATMAP — standalone
# Direct column = ONLY cognate SAg per patient:
#   P15 / P37 (TRBV7-9)  -> SEA
#   P21 / P39 (TRBV20-1) -> TSST1
# Non-cognate (SEA on P21/P39, TSST1 on P15/P37) is dropped.
# ==============================================================================

suppressMessages({
  library(dplyr)
  library(DESeq2)
  library(ComplexHeatmap)
  library(circlize)
})

# ==============================================================================
# PATHS / PARAMS
# ==============================================================================
PROJ   <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2"
PB_DIR <- file.path(PROJ, "CB_pseudobulk")
FIGDIR <- file.path(PB_DIR, "DESEQ2_heatmap")
dir.create(FIGDIR, recursive=TRUE, showWarnings=FALSE)

timepoints <- c("2h","4h","24h","72h","144h")
patients <- c("P15","P37","P21","P39")

# Filter parameters (synced with bubble plot)
LFC_THRESH      <- 1
FDR_THRESH      <- 0.01
BASEMEAN_THRESH <- 20
TOP_N_PER_TP    <- 10

# Reproducibility filter (synced with bubble plot)
REPRO_DET   <- 0.05
REPRO_N_PAT <- 3
DET_DIR <- file.path(PB_DIR, "perpatient_decrate")

# cognate SAg per patient
cognate <- c(P15="SEA", P37="SEA", P21="TSST1", P39="TSST1")
trbv    <- c(P15="TRBV7-9", P37="TRBV7-9", P21="TRBV20-1", P39="TRBV20-1")

# ==============================================================================
# LOAD DESeq2 RESULTS (only need Direct_vs_PBS per timepoint for gene picking)
# ==============================================================================
load_res <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors=FALSE) else NULL
}

results_A <- list()
for (tp in timepoints) {
  key  <- paste0("Direct_vs_PBS_", tp)
  path <- file.path(PB_DIR, "Direct_vs_PBS", paste0(key, ".csv"))
  results_A[[paste0("A_", key)]] <- load_res(path)
}

# ==============================================================================
# PICK TOP GENES (Direct vs PBS, padj<0.05, LFC>1.5, top10 per TP)
# ==============================================================================
# ---- Step 1: DESeq2 hits per TP ----
candidates <- lapply(timepoints, function(tp) {
  res <- results_A[[paste0("A_Direct_vs_PBS_", tp)]]
  if (is.null(res)) return(NULL)
  res %>%
    filter(!is.na(padj), padj < FDR_THRESH,
           log2FoldChange > LFC_THRESH, baseMean > BASEMEAN_THRESH) %>%
    filter(!grepl("^(AL|AC|AP|BX|Z)\\d+", gene)) %>%
    mutate(timepoint_tested = tp)
}) %>% bind_rows()

cat("\n=== Gene filtering ===\n")
cat("Step 1 — DESeq2 hits (LFC>", LFC_THRESH, ", padj<", FDR_THRESH,
    ", baseMean>", BASEMEAN_THRESH, "): ",
    length(unique(candidates$gene)), " unique genes\n", sep="")

# ---- Step 2: top N per TP, dedup ----
top_per_tp <- lapply(timepoints, function(tp) {
  candidates %>%
    filter(timepoint_tested == tp) %>%
    arrange(desc(log2FoldChange)) %>%
    head(TOP_N_PER_TP) %>%
    mutate(peak_tp = tp)
}) %>% bind_rows() %>% distinct(gene, .keep_all=TRUE)

cat("Step 2 — top ", TOP_N_PER_TP, " per TP, dedup: ",
    nrow(top_per_tp), " genes\n", sep="")

# ⚠️ ---- Step 3: reproducibility filter (delete this block if not wanted) ----
det_repro <- readRDS(file.path(DET_DIR, "allgenes_detrate_perpatient.rds")) %>%
  mutate(Treatment = as.character(Treatment),
         Patient   = as.character(Patient)) %>%
  filter(mapply(function(p,t) cognate[p] == t, Patient, Treatment)) %>%
  filter(Gene %in% top_per_tp$gene) %>%
  group_by(Gene, Patient) %>%
  summarise(any_hit = any(DetRate >= REPRO_DET, na.rm=TRUE), .groups="drop") %>%
  group_by(Gene) %>%
  summarise(n_patients_hit = sum(any_hit), .groups="drop")

genes_pass <- det_repro$Gene[det_repro$n_patients_hit >= REPRO_N_PAT]
dropped    <- setdiff(top_per_tp$gene, genes_pass)

top_genes_df <- top_per_tp %>% filter(gene %in% genes_pass)

cat("Step 3 — reproducibility (≥", REPRO_DET*100, "% in ≥",
    REPRO_N_PAT, " Direct patients): ", nrow(top_genes_df),
    " genes (dropped ", length(dropped), ")\n", sep="")
if (length(dropped) > 0)
  cat("  Dropped: ", paste(dropped, collapse=", "), "\n", sep="")
# ⚠️ ---- end reproducibility block ----

heatmap_genes <- top_genes_df$gene
cat("Final heatmap genes: ", length(heatmap_genes), "\n\n", sep="")
stopifnot(length(heatmap_genes) >= 2)

# ==============================================================================
# LOAD MATRIX + METADATA
# ==============================================================================
all_pb   <- readRDS(file.path(PB_DIR, "CB_pseudobulk_matrix.rds"))
smeta_hm <- read.csv(file.path(PB_DIR, "CB_pseudobulk_metadata.csv"),
                     row.names=1, stringsAsFactors=FALSE)

# ----- COGNATE-AWARE Broad_Type -----
smeta_hm$Broad_Type <- NA_character_
smeta_hm$Broad_Type[smeta_hm$treatment == "PBS"] <- "Control"
smeta_hm$Broad_Type[smeta_hm$treatment == "SEB"] <- "Indirect"

# Direct = patient × cognate-SAg match
is_direct <- mapply(function(pat, trt) {
  pat %in% names(cognate) && trt == cognate[pat]
}, smeta_hm$patient, smeta_hm$treatment)
smeta_hm$Broad_Type[is_direct] <- "Direct"

# Drop everything else (non-cognate SAg samples) + zero-cell samples
keep <- !is.na(smeta_hm$Broad_Type) & smeta_hm$n_cells > 0
smeta_hm <- smeta_hm[keep, ]

smeta_hm$Broad_Type <- factor(smeta_hm$Broad_Type,
                              levels=c("Control","Indirect","Direct"))

cat("Samples kept:", nrow(smeta_hm), "\n")
print(table(smeta_hm$Broad_Type, smeta_hm$treatment))

# ==============================================================================
# BUILD VST MATRIX
# ==============================================================================
# size factor 用全矩阵算 (避免稀疏问题)
cm_full <- as.matrix(all_pb[, rownames(smeta_hm), drop=FALSE])
storage.mode(cm_full) <- "integer"

dds_full <- DESeqDataSetFromMatrix(
  cm_full,
  data.frame(g=factor(smeta_hm$group), row.names=rownames(smeta_hm)),
  ~ 1
)
dds_full <- estimateSizeFactors(dds_full)

# VST 在全矩阵上，然后 subset 出 heatmap gene
vst_full <- assay(varianceStabilizingTransformation(dds_full, blind=TRUE))
vst_mat  <- vst_full[heatmap_genes[heatmap_genes %in% rownames(vst_full)], ]

# ==============================================================================
# ORDER COLUMNS + ROWS
# ==============================================================================
col_order <- rownames(smeta_hm)[order(
  smeta_hm$Broad_Type,
  match(smeta_hm$timepoint, timepoints),
  match(smeta_hm$patient,   c("P15","P37","P21","P39"))
)]
vst_ord <- vst_mat[, col_order, drop=FALSE]

row_ord <- top_genes_df %>%
  filter(gene %in% rownames(vst_ord)) %>%
  mutate(tp_rank = match(peak_tp, timepoints)) %>%
  arrange(tp_rank, padj)
vst_ord    <- vst_ord[row_ord$gene, , drop=FALSE]
vst_scaled <- t(scale(t(vst_ord)))

# ==============================================================================
# COLORS
# ==============================================================================
col_fun <- colorRamp2(c(-2, 0, 2), c("#08519C", "white", "#CB181D"))

sm_ord <- smeta_hm[col_order, ]
sm_ord$TRBV <- trbv[sm_ord$patient]

top_ann <- HeatmapAnnotation(
  Timepoint = sm_ord$timepoint,
  Treatment = sm_ord$treatment,
  Patient   = sm_ord$patient,
  TRBV      = sm_ord$TRBV,
  col = list(
    Timepoint = c("2h"="#FEE5D9","4h"="#FCAE91","24h"="#FB6A4A",
                  "72h"="#DE2D26","144h"="#A50F15"),
    Treatment = c(PBS="#BDBDBD", SEA="#FCAE91", SEB="#4393C3", TSST1="#CB181D"),
    Patient   = c(P15="#F1948A", P37="#C0392B", P21="#82E0AA", P39="#1E8449"),
    TRBV      = c("TRBV7-9"="#922B21", "TRBV20-1"="#196F3D")
  ),
  annotation_name_side = "left",
  simple_anno_size     = unit(4, "mm"),
  gap                  = unit(1, "mm")
)

left_ann <- rowAnnotation(
  Peak_TP = row_ord$peak_tp,
  col = list(Peak_TP = c(
    "2h"="#FEE5D9","4h"="#FCAE91","24h"="#FB6A4A",
    "72h"="#DE2D26","144h"="#A50F15"
  )),
  simple_anno_size     = unit(5, "mm"),
  annotation_name_side = "top"
)

# ==============================================================================
# HEATMAP
# ==============================================================================
ht <- Heatmap(
  vst_scaled,
  name             = "z-score",
  col              = col_fun,
  column_split     = sm_ord$Broad_Type,
  column_title     = c("Control", "Indirect\n(SEB)", "Direct\n(direct SAg)"),
  column_title_gp  = gpar(fontsize=14, fontface="bold",
                          col=c("#636363", "#4393C3", "#CB181D")),
  column_gap       = unit(5, "mm"),
  cluster_rows     = FALSE,
  cluster_columns  = FALSE,
  row_split        = factor(row_ord$peak_tp, levels=timepoints),
  row_title_gp     = gpar(fontsize=10, fontface="bold"),
  row_gap          = unit(3, "mm"),
  show_column_names = FALSE,
  row_names_gp     = gpar(fontsize=11, fontface="italic"),
  row_names_side   = "right",
  border           = TRUE,
  border_gp        = gpar(col="black", lwd=1.2),
  top_annotation   = top_ann,
  left_annotation  = left_ann,
  heatmap_legend_param = list(
    title     = "z-score",
    title_gp  = gpar(fontsize=11, fontface="bold"),
    labels_gp = gpar(fontsize=9)
  )
)

n_genes <- nrow(vst_scaled)
pdf_h   <- max(8, n_genes * 0.28 + 6)
out_pdf <- file.path(FIGDIR, "Heatmap_only.pdf")

cairo_pdf(out_pdf, width=18, height=pdf_h)
draw(ht,
     padding = unit(c(5, 5, 5, 15), "mm"),
     heatmap_legend_side    = "right",
     annotation_legend_side = "right")
dev.off()

cat("Saved:", out_pdf, "\n")
cat("===== DONE =====\n")