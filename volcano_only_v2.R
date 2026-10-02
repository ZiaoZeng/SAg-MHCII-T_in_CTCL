#!/usr/bin/env Rscript
# ==============================================================================
# VOLCANO PLOTS - tweaked v2
#   - bigger gene labels, fewer if crowded
#   - y-axis always >= 10, x-axis always >= |2.5|
#   - sig counts annotated top-left (Down) and top-right (Up)
# ==============================================================================

suppressMessages({
  library(ggplot2)
  library(ggrepel)
  library(ggrastr)
  library(dplyr)
  library(patchwork)
})

# ------------------------------------------------------------------ paths ----
PROJ   <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2"
PB_DIR <- file.path(PROJ, "CB_pseudobulk")
FIGDIR <- file.path(PB_DIR, "volcanoplot_deseq2_malignantpseudobulk")
dir.create(FIGDIR, recursive = TRUE, showWarnings = FALSE)

timepoints <- c("2h", "4h", "24h", "72h", "144h")
tp_colors  <- c("2h"="#DE2D26", "4h"="#DE2D26", "24h"="#DE2D26",
                "72h"="#DE2D26", "144h"="#DE2D26")

# ------------------------------------------------------------------ theme ----
gg_theme <- theme_bw(base_size = 11) +
  theme(
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    axis.title       = element_text(face = "bold", size = 10),
    legend.position  = "none"
  )

# ------------------------------------------------------------------ loader ---
load_res <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors = FALSE)
  else { cat("  WARN: not found:", path, "\n"); NULL }
}

# Direct vs PBS + Indirect vs PBS
results_A <- list()
for (tp in timepoints)
  for (comp in c("Direct", "Indirect")) {
    key <- paste0(comp, "_vs_PBS_", tp)
    results_A[[key]] <- load_res(
      file.path(PB_DIR, paste0(comp, "_vs_PBS"), paste0(key, ".csv"))
    )
  }

# Direct vs Indirect
results_D <- list()
for (tp in timepoints) {
  key <- paste0("Direct_vs_Indirect_", tp)
  results_D[[key]] <- load_res(
    file.path(PB_DIR, "Direct_vs_Indirect", paste0(key, ".csv"))
  )
}

# ------------------------------------------------------------------ plotter --
# label_size bigger now (4.0). n_labels caps how many genes get labeled (8).
make_volcano_raster <- function(res, title, title_color = "black",
                                label_size = 4.0, n_labels = 12) {
  if (is.null(res)) return(NULL)
  
  df <- res %>%
    mutate(
      sig = case_when(
        padj < 0.05 & log2FoldChange >  1 & baseMean > 20 ~ "Up",
        padj < 0.05 & log2FoldChange < -1 & baseMean > 20 ~ "Down",
        TRUE ~ "NS"
      ),
      neg_log10_padj = pmin(-log10(padj + 1e-300), 300)
    ) %>%
    filter(!is.na(padj))
  
  # significant counts
  n_up   <- sum(df$sig == "Up")
  n_down <- sum(df$sig == "Down")
  
  # fewer, bigger labels -> top 8 by padj, no junk gene names
  top_lab <- df %>%
    filter(sig != "NS") %>%
    filter(!grepl("^(LINC|MIR|SNHG|MALAT|NEAT|AL[0-9]|AC[0-9]|AP[0-9]|BX[0-9])", gene)) %>%
    arrange(padj) %>%
    head(n_labels)
  
  # axis limits: enforce minimums
  xmax <- max(2.5, ceiling(max(abs(df$log2FoldChange), na.rm = TRUE)))
  ymax <- max(10,  ceiling(max(df$neg_log10_padj,      na.rm = TRUE)))
  
  ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj, color = sig)) +
    rasterize(geom_point(alpha = 0.4, size = 0.6), dpi = 150) +
    geom_text_repel(
      data          = top_lab,
      aes(label = gene),
      size          = label_size,
      fontface      = "italic",
      max.overlaps  = Inf,
      segment.color = "grey60",
      segment.size  = 0.3,
      box.padding   = 0.4,
      point.padding = 0.2,
      min.segment.length = 0,
      show.legend   = FALSE
    ) +
    scale_color_manual(values = c(Up = "#CB181D", Down = "#08519C", NS = "grey80")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed",
               color = "grey50", linewidth = 0.35) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "grey50", linewidth = 0.35) +
    coord_cartesian(xlim = c(-xmax, xmax), ylim = c(0, ymax), clip = "off") +
    labs(
      title    = title,
      subtitle = paste0("Down: ", n_down, "    Up: ", n_up),
      x = "log2FC", y = "-log10(adj.p)"
    ) +
    gg_theme +
    theme(
      plot.title    = element_text(hjust = 0.5, face = "bold",
                                   size = 11, color = title_color),
      plot.subtitle = element_text(hjust = 0.5, size = 10, face = "bold", color = "grey25")
    )
}

# ====================================================== PDF 1: Direct + Indirect vs PBS
cat("Building PDF 1: Direct vs PBS + Indirect vs PBS ...\n")

v_direct <- lapply(timepoints, function(tp)
  make_volcano_raster(results_A[[paste0("Direct_vs_PBS_", tp)]],
                      paste0("Direct vs PBS - ", tp), tp_colors[tp]))

v_indirect <- lapply(timepoints, function(tp)
  make_volcano_raster(results_A[[paste0("Indirect_vs_PBS_", tp)]],
                      paste0("Indirect (SEB) vs PBS - ", tp), "#4393C3"))

panel_PBS <- wrap_plots(
  c(Filter(Negate(is.null), v_direct),
    Filter(Negate(is.null), v_indirect)),
  nrow = 2
) +
  plot_annotation(
    title = "Volcano Plots - Row 1: Direct (cognate SAg) vs PBS  |  Row 2: Indirect (SEB) vs PBS",
    theme = theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))
  )

pdf_pbs <- file.path(FIGDIR, "volcano_DirectIndirect_vs_PBS.pdf")
pdf(pdf_pbs, width = 14, height = 8); print(panel_PBS); dev.off()
cat("  Saved:", pdf_pbs, "\n")

# ====================================================== PDF 2: Direct vs Indirect
cat("Building PDF 2: Direct vs Indirect ...\n")

v_DvsI <- lapply(timepoints, function(tp)
  make_volcano_raster(results_D[[paste0("Direct_vs_Indirect_", tp)]],
                      paste0("Direct vs Indirect - ", tp), "#6A3D9A"))

panel_DvsI <- wrap_plots(
  Filter(Negate(is.null), v_DvsI),
  nrow = 1
) +
  plot_annotation(
    title = "Volcano Plots - Direct vs Indirect (cognate vs non-cognate SAg)",
    theme = theme(plot.title = element_text(hjust = 0, face = "bold", size = 12))
  )

pdf_dvsi <- file.path(FIGDIR, "volcano_Direct_vs_Indirect.pdf")
pdf(pdf_dvsi, width = 14, height = 4); print(panel_DvsI); dev.off()
cat("  Saved:", pdf_dvsi, "\n")

cat("\nDONE.\n")