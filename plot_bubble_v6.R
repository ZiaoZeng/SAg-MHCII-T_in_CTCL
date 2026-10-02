#!/usr/bin/env Rscript
# ==============================================================================
# Bubble plot v6 — 3 blocks: PBS | Indirect (SEB) | Direct (cognate SAg)
# Thick solid black between blocks, dashed grey between patients
# ==============================================================================

suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(DESeq2); library(scales)
  if (!requireNamespace("ggh4x", quietly=TRUE)) install.packages("ggh4x")
  library(ggh4x)
  library(grid); library(gtable)
})

PROJ    <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2"
PB_DIR  <- file.path(PROJ, "CB_pseudobulk")
DET_DIR <- file.path(PB_DIR, "perpatient_decrate")
FIGDIR  <- file.path(PB_DIR, "scatter_bubble")
dir.create(FIGDIR, recursive=TRUE, showWarnings=FALSE)

timepoints <- c("2h","4h","24h","72h","144h")
patients   <- c("P15","P37","P21","P39")
direct_sag <- c(P15="SEA", P37="SEA", P21="TSST1", P39="TSST1")
ctcl_lab   <- c(P15="CTCL15", P37="CTCL37", P21="CTCL21", P39="CTCL39")
cognate <- c(P15="SEA", P37="SEA", P21="TSST1", P39="TSST1")

LFC_THRESH      <- 1     # ← 从 2 改到 0.5
FDR_THRESH      <- 0.01
BASEMEAN_THRESH <- 20
TOP_N_PER_TP    <- 10
DET_CUTOFF      <- 0.03
ZCAP            <- 2

# Reproducibility filter
REPRO_DET   <- 0.05  
REPRO_N_PAT <- 3     

# ==============================================================================
# 1) Pick + order genes EXACTLY like heatmap
# ==============================================================================
load_res <- function(tp) {
  p <- file.path(PB_DIR, "Direct_vs_PBS", paste0("Direct_vs_PBS_", tp, ".csv"))
  if (!file.exists(p)) return(NULL)
  read.csv(p, stringsAsFactors=FALSE)
}

# ---- Step 1: DESeq2 criteria + top N per TP ----
candidates <- lapply(timepoints, function(tp) {
  res <- load_res(tp); if (is.null(res)) return(NULL)
  res %>%
    filter(!is.na(padj), padj < FDR_THRESH,
           log2FoldChange > LFC_THRESH, baseMean > BASEMEAN_THRESH) %>%
    filter(!grepl("^(AL|AC|AP|BX|Z)\\d+", gene)) %>%
    mutate(timepoint_tested = tp)
}) %>% bind_rows()

cat("\n=== Gene filtering diagnostics ===\n")
cat("Step 1 — DESeq2 hits (LFC>", LFC_THRESH,
    ", padj<", FDR_THRESH, ", baseMean>", BASEMEAN_THRESH,
    "): ", length(unique(candidates$gene)), " unique genes\n", sep="")

# ---- Step 2: top N per TP, then dedup → peak_tp = first TP gene appeared ----
top_per_tp <- lapply(timepoints, function(tp) {
  candidates %>%
    filter(timepoint_tested == tp) %>%
    arrange(desc(log2FoldChange)) %>%
    head(TOP_N_PER_TP) %>%
    mutate(peak_tp = tp)
}) %>% bind_rows() %>% distinct(gene, .keep_all=TRUE)

cat("Step 2 — top", TOP_N_PER_TP, "per TP, dedup: ",
    nrow(top_per_tp), " genes\n", sep="")

# ---- Step 3: reproducibility filter (≥REPRO_N_PAT Direct patients with ≥REPRO_DET) ----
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

# row order same as before — by peak_tp, within group by padj
row_ord <- top_genes_df %>%
  mutate(tp_rank = match(peak_tp, timepoints)) %>%
  arrange(tp_rank, padj)
genes_use   <- row_ord$gene
peak_tp_map <- setNames(row_ord$peak_tp, row_ord$gene)

cat("Final genes for bubble plot: ", length(genes_use), "\n\n", sep="")

# ==============================================================================
# 2) Size factor + VST on FULL matrix, then subset
# ==============================================================================
all_pb <- readRDS(file.path(PB_DIR, "CB_pseudobulk_matrix.rds"))
smeta  <- read.csv(file.path(PB_DIR, "CB_pseudobulk_metadata.csv"),
                   row.names=1, stringsAsFactors=FALSE)

smeta$treatment <- ifelse(smeta$treatment == "TSST", "TSST1", smeta$treatment)

smeta$block <- NA_character_
is_direct <- mapply(function(pat, trt) {
  pat %in% names(direct_sag) && trt == direct_sag[pat]
}, smeta$patient, smeta$treatment)
smeta$block[is_direct]                <- "Direct"
smeta$block[smeta$treatment == "SEB"] <- "Indirect"
smeta$block[smeta$treatment == "PBS"] <- "PBS"

keep_s <- !is.na(smeta$block) &
  smeta$patient %in% patients &
  smeta$timepoint %in% timepoints &
  smeta$n_cells > 0
smeta  <- smeta[keep_s, ]
cat("Pseudobulk samples kept:", nrow(smeta), "(expect ~60)\n")

cm_full <- as.matrix(all_pb[, rownames(smeta), drop=FALSE])
storage.mode(cm_full) <- "integer"
cm_full <- cm_full[rowSums(cm_full) > 0, , drop=FALSE]
cat("Genes in full matrix for VST:", nrow(cm_full), "\n")

dds_full <- DESeqDataSetFromMatrix(
  cm_full,
  data.frame(g = factor(seq_len(ncol(cm_full))), row.names = colnames(cm_full)),
  ~ 1
)
dds_full <- estimateSizeFactors(dds_full)
vst_full <- assay(varianceStabilizingTransformation(dds_full, blind=TRUE))

vst <- vst_full[intersect(genes_use, rownames(vst_full)), , drop=FALSE]
cat("Genes kept in VST subset:", nrow(vst), "\n")
z   <- t(scale(t(vst)))

z_df <- as.data.frame(z) %>%
  tibble::rownames_to_column("Gene") %>%
  pivot_longer(-Gene, names_to="sample_id", values_to="zscore") %>%
  left_join(smeta %>%
              tibble::rownames_to_column("sample_id") %>%
              select(sample_id, patient, treatment, timepoint, block),
            by="sample_id")

rm(cm_full, dds_full, vst_full); gc()

# ==============================================================================
# 3) Per-patient detection rate
# ==============================================================================
det <- readRDS(file.path(DET_DIR, "allgenes_detrate_perpatient.rds")) %>%
  mutate(Treatment = as.character(Treatment),
         Timepoint = as.character(Timepoint),
         Patient   = as.character(Patient))
det$Treatment[det$Treatment == "TSST"] <- "TSST1"

det <- det %>%
  filter(Gene %in% genes_use,
         Patient %in% patients,
         Timepoint %in% timepoints,
         Treatment %in% c("SEA","TSST1","SEB","PBS"))

det$block <- NA_character_
det$block[mapply(function(p,t) direct_sag[p] == t,
                 det$Patient, det$Treatment)] <- "Direct"
det$block[det$Treatment == "SEB"] <- "Indirect"
det$block[det$Treatment == "PBS"] <- "PBS"
det <- det %>% filter(!is.na(block))

# ==============================================================================
# 4) Merge z + det
# ==============================================================================
det2 <- det
det2$patient   <- as.character(det2$Patient)
det2$timepoint <- as.character(det2$Timepoint)

bub <- dplyr::left_join(
  det2,
  dplyr::select(z_df, Gene, patient, timepoint, block, zscore),
  by = c("Gene", "patient", "timepoint", "block")
)

cat("rows total:", nrow(bub),
    "| rows with z:", sum(!is.na(bub$zscore)),
    "| NA z:", sum(is.na(bub$zscore)), "\n")

bub <- bub %>% filter(!is.na(DetRate), DetRate >= DET_CUTOFF)

bub$Patient   <- factor(bub$Patient,   levels=patients)
levels(bub$Patient) <- ctcl_lab[levels(bub$Patient)]
bub$Timepoint <- factor(bub$Timepoint, levels=timepoints)
bub$block     <- factor(bub$block,     levels=c("PBS","Indirect","Direct"))
bub$Gene      <- factor(bub$Gene,      levels=rev(genes_use))
bub$peak_tp   <- factor(peak_tp_map[as.character(bub$Gene)], levels=timepoints)
bub$zcap      <- pmax(pmin(bub$zscore, ZCAP), -ZCAP)

bub$block_lab <- factor(
  ifelse(bub$block == "Direct",   "Direct stimulation",
         ifelse(bub$block == "Indirect", "Indirect (SEB)", "PBS (control)")),
  levels=c("PBS (control)", "Indirect (SEB)", "Direct stimulation")
)

# ==============================================================================
# 5) PLOT
# ==============================================================================
base_theme <- theme_classic(base_size = 11) +
  theme(
    strip.background  = element_blank(),
    axis.ticks        = element_line(color="black", linewidth=0.3),
    axis.text         = element_text(color="black"),
    plot.title        = element_text(face="bold", hjust=0.5, size=12),
    legend.title      = element_text(face="bold", size=10),
    panel.grid.major  = element_line(color="grey93", linewidth=0.3)
  )

p <- ggplot(bub, aes(x=Timepoint, y=Gene, size=DetRate, fill=zcap)) +
  geom_point(shape=21, color="grey20", stroke=0.2) +
  scale_y_discrete(position = "right") +
  scale_fill_gradientn(
    colours = c("#2166AC","#67A9CF","#F7F7F7","#EF8A62","#B2182B"),
    values  = scales::rescale(c(-ZCAP, -1, 0, 1, ZCAP)),
    limits  = c(-ZCAP, ZCAP),
    name    = "z-score",
    guide   = guide_colorbar(barwidth=0.8, barheight=6)
  ) +
  scale_size_area(
    name     = "% positive",
    max_size = 5.5,
    limits   = c(DET_CUTOFF, 0.70),
    breaks   = c(0.10, 0.30, 0.50, 0.70),
    labels   = c("10", "30", "50", "70"),
    oob      = scales::squish
  ) +
  ggh4x::facet_nested(
    peak_tp ~ block_lab + Patient,
    scales    = "free_y",
    space     = "free_y",
    switch    = "y",
    nest_line = element_line(color="black", linewidth=0.4)
  ) +
  labs(x = NULL, y = NULL) +
  base_theme +
  theme(
    axis.text.x        = element_text(angle=45, hjust=1, vjust=1, size=8),
    axis.text.y        = element_text(face="italic", size=9),
    axis.line          = element_blank(),
    panel.border       = element_blank(),
    # wider gap at block boundaries (gap #4 and #8 of 11) so solid line breathes
    panel.spacing.x    = unit(c(1.2,1.2,1.2, 6, 1.2,1.2,1.2, 6, 1.2,1.2,1.2), "mm"),
    panel.spacing.y    = unit(1, "mm"),
    strip.background   = element_blank(),
    strip.text.x       = element_text(face="bold", size=9, color="black"),
    strip.text.y.left  = element_text(angle=0, face="bold", size=9, color="black"),
    strip.placement    = "outside",
    legend.position    = "right",
    legend.title       = element_text(face="bold", size=9),
    legend.text        = element_text(size=8),
    legend.key.size    = unit(3.5, "mm"),
    plot.margin        = margin(4, 6, 4, 4)
  )

# ==============================================================================
# 6) Separator lines:
#    - THICK solid black between blocks (gap 4 and 8)
#    - dashed grey between patients within a block
# ==============================================================================
add_separators <- function(plot_obj) {
  gt <- ggplotGrob(plot_obj)
  panels <- gt$layout[grepl("^panel", gt$layout$name), ]
  panel_cols <- sort(unique(panels$l))
  gap_cols <- head(panel_cols, -1) + 1   # 11 gaps
  top_row <- min(panels$t)
  bot_row <- max(panels$b)
  
  block_gaps <- c(4, 8)
  for (i in seq_along(gap_cols)) {
    if (i %in% block_gaps) {
      gp <- gpar(col="black",  lwd=1.8, lty="solid")   # thicker block line
    } else {
      gp <- gpar(col="grey60", lwd=0.4, lty="dashed")
    }
    gt <- gtable_add_grob(
      gt,
      segmentsGrob(
        x0=unit(0.5,"npc"), x1=unit(0.5,"npc"),
        y0=unit(0,"npc"),   y1=unit(1,"npc"),
        gp=gp
      ),
      t=top_row, b=bot_row, l=gap_cols[i], r=gap_cols[i],
      z=Inf, name=paste0("sep_", i)
    )
  }
  gt
}

gt <- add_separators(p)

# ==============================================================================
# 7) Save
# ==============================================================================
n_genes <- length(genes_use)
pdf_w   <- 11.5
pdf_h   <- max(4, n_genes * 0.17 + 1.8)

pdf(file.path(FIGDIR, "Bubble_perpatient_v6.pdf"),
    width=pdf_w, height=pdf_h)
grid.newpage(); grid.draw(gt)
dev.off()

cat("Saved:", file.path(FIGDIR, "Bubble_perpatient_v6.pdf"),
    sprintf("(%.1f x %.1f in)\n", pdf_w, pdf_h))
cat("Genes plotted:", n_genes, "\n")
cat("Bubble rows after cutoff:", nrow(bub), "\n")
cat("===== DONE =====\n")