#!/usr/bin/env Rscript
# ============================================================================
# Supplementary Figure S2 — gene set enrichment analysis against
#            the MSigDB Hallmark collection.
#
# Each panel below runs inside its own local() block, so the panels can be
# run as one script without their variables colliding. Run from this
# directory, or source the file; SCRIPT_DIR resolves the shared files.
# ============================================================================

SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
})
source(file.path(SCRIPT_DIR, "config.R"))


# ----------------------------------------------------------------------------
# S2  Hallmark GSEA
# ----------------------------------------------------------------------------
local({
  # ==============================================================================
  # Supplementary figure — Hallmark GSEA of the malignant-cell pseudobulk.
  # For Referee 2, major point 5.
  #
  # All 47 testable Hallmark gene sets x 5 timepoints, the three comparisons side
  # by side. No gene set is selected by hand, so the panel carries no
  # cherry-picking; rows are ordered by the largest NES reached in Direct vs PBS.
  # Significance is not marked on the tiles — the full statistics (NES, p, padj,
  # leading edge) go to the supplementary table.
  #
  # Colours are the manuscript's heatmap scale, the same
  # colorRamp2(c(-2, 0, 2), c("#08519C", "white", "#CB181D")) used by
  # ../DESEQ2_heatmap/DESEQ2heatmap4patient.R for Figure 4E, saturating at |NES| 3.
  # ==============================================================================

  local({ lp <- Sys.getenv("CTCL_LIBPATH"); if (nzchar(lp) && dir.exists(lp)) .libPaths(lp) })
  suppressMessages({
    library(ggplot2)
    library(dplyr)
    library(scales)
  })

  DIR  <- file.path(PB_DIR, "pathway_analysis_hallmark")
  FONT <- "Arial"
  TP   <- c("2h", "4h", "24h", "72h", "144h")
  CMP  <- c(Direct_vs_PBS      = "Direct vs PBS",
            Indirect_vs_PBS    = "Indirect vs PBS",
            Direct_vs_Indirect = "Direct vs Indirect")

  # manuscript heatmap scale (Figure 4E)
  HEAT_LOW <- "#08519C"; HEAT_MID <- "white"; HEAT_HIGH <- "#CB181D"
  SAT      <- 3            # |NES| at which the colour saturates

  g <- read.csv(file.path(DIR, "gsea_hallmark_full.csv"), stringsAsFactors = FALSE) %>%
    mutate(set        = gsub("_", " ", sub("^HALLMARK_", "", ID)),
           Timepoint  = factor(Timepoint, levels = TP),
           Comparison = factor(Comparison, levels = names(CMP), labels = CMP))

  # Keep only sets MSigDB's size filter left testable in all 15 cells, so no row is
  # drawn half empty. 50 Hallmark sets -> 47 shown; all 50 are in the CSV.
  full <- g %>% count(set) %>% filter(n == 15) %>% pull(set)
  cat("sets testable in all 15 cells:", length(full), "of", dplyr::n_distinct(g$set), "\n")
  g <- dplyr::filter(g, set %in% full)

  ord <- g %>%
    filter(Comparison == "Direct vs PBS") %>%
    group_by(set) %>% summarise(top = max(NES, na.rm = TRUE), .groups = "drop") %>%
    arrange(top)
  g$set <- factor(g$set, levels = ord$set)

  cat("gene sets:", nlevels(g$set), " rows:", nrow(g),
      " NES range:", sprintf("%.2f to %.2f", min(g$NES), max(g$NES)), "\n")

  p <- ggplot(g, aes(Timepoint, set, fill = NES)) +
    geom_tile(colour = NA) +
    facet_wrap(~ Comparison, nrow = 1) +
    scale_fill_gradient2(low = HEAT_LOW, mid = HEAT_MID, high = HEAT_HIGH,
                         midpoint = 0, limits = c(-SAT, SAT), oob = scales::squish,
                         breaks = c(-3, 0, 3), labels = c("\u2264 -3", "0", "\u2265 3"),
                         name = "NES",
                         guide = guide_colourbar(barwidth = unit(26, "mm"),
                                                 barheight = unit(2.6, "mm"),
                                                 frame.colour = "black",
                                                 frame.linewidth = 0.3,
                                                 ticks = FALSE,
                                                 title.vjust = 1)) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    theme_void(base_size = 7, base_family = FONT) +
    theme(
      text              = element_text(family = FONT, colour = "black"),
      strip.background  = element_blank(),
      strip.text        = element_text(size = 8, face = "bold", hjust = 0.5,
                                       colour = "black", margin = margin(b = 3)),
      strip.clip        = "off",
      panel.background  = element_blank(),
      panel.border      = element_rect(colour = "black", linewidth = 0.4,
                                       fill = NA),
      panel.grid        = element_blank(),
      panel.spacing.x   = unit(3, "mm"),
      axis.text.x       = element_text(size = 7, colour = "black",
                                       margin = margin(t = 2)),
      axis.text.y       = element_text(size = 7, colour = "black", hjust = 1,
                                       margin = margin(r = 2)),
      axis.title        = element_blank(),
      legend.position   = "bottom",
      legend.title      = element_text(size = 7.5, face = "bold", colour = "black"),
      legend.text       = element_text(size = 7, colour = "black"),
      legend.margin     = margin(t = 2),
      plot.margin       = margin(4, 4, 2, 2))

  cairo_pdf(file.path(DIR, "SuppFig_GSEA_hallmark.pdf"),
            width = 6.9, height = 6.4, family = FONT)
  print(p)
  invisible(dev.off())

  ggsave(file.path(DIR, "SuppFig_GSEA_hallmark.png"), p,
         width = 6.9, height = 6.4, dpi = 300, bg = "white")

  write.csv(g %>% dplyr::select(Comparison, Timepoint, set, setSize, NES,
                                pvalue, p.adjust) %>%
              dplyr::arrange(Comparison, set, Timepoint),
            file.path(DIR, "SuppFig_GSEA_hallmark_values.csv"), row.names = FALSE)

  cat("written: SuppFig_GSEA_hallmark.pdf/.png/_values.csv\n")
})
