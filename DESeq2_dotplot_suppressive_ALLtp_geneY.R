#!/usr/bin/env Rscript
# ==============================================================================
# DESeq2 dot plot — suppressive markers, ALL timepoints
#   X : timepoint (2h -> 144h, left to right)
#   Y : gene (italic, first marker at TOP)
#   Facet cols : Indirect (left) / Direct (right)
#   Size : mean detection rate across relevant patients
#   Fill : log2FoldChange from DESeq2 (per contrast per timepoint)
# ==============================================================================

suppressMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(scales)
})

# ---- PARAMETERS -----------------------------------------------------------
timepoints <- c("2h", "4h", "24h", "72h", "144h")
BASE    <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2/CB_pseudobulk"
DET_RDS <- file.path(BASE, "perpatient_decrate", "allgenes_detrate_perpatient.rds")
OUT_DIR <- file.path(BASE, "suppressive_markers")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

suppressive_markers <- c("PDCD1", "CTLA4", "HAVCR2", "LAG3", "TIGIT",
                         "ENTPD1", "CD38",
                         "FASLG", "CD274", "ICOS", "CD70",
                          "IL2RA")

direct_sag <- c(P15 = "SEA", P37 = "SEA", P21 = "TSST1", P39 = "TSST1")

# ==============================================================================
# 1. DESeq2 log2FC for ALL timepoints, both contrasts
# ==============================================================================
cat("=== Loading DESeq2 results (all timepoints) ===\n")
read_deg <- function(comp, tp) {
  f <- file.path(BASE, paste0(comp, "_vs_PBS"),
                 paste0(comp, "_vs_PBS_", tp, ".csv"))
  if (!file.exists(f)) { cat("  MISSING:", f, "\n"); return(NULL) }
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- d[d$gene %in% suppressive_markers, ]
  if (nrow(d) == 0) return(NULL)
  data.table(Group     = comp,
             Timepoint = tp,
             gene      = d$gene,
             log2FC    = d$log2FoldChange,
             padj      = d$padj,
             baseMean  = d$baseMean)
}
deg <- rbindlist(lapply(
  expand.grid(comp = c("Direct","Indirect"), tp = timepoints,
              stringsAsFactors = FALSE) %>%
    apply(1, as.list),
  function(x) read_deg(x$comp, x$tp)
))
cat("Rows per (Group, Timepoint):\n")
print(deg[, .N, by = .(Group, Timepoint)])

# ==============================================================================
# 2. Detection rate (all timepoints) -> average per (Group, TP, gene)
# ==============================================================================
cat("\n=== Loading per-patient detection rate ===\n")
det <- readRDS(DET_RDS) %>%
  as.data.table() %>%
  .[Timepoint %in% timepoints & Gene %in% suppressive_markers]

det[, Treatment := as.character(Treatment)]
det[Treatment == "TSST", Treatment := "TSST1"]
det[, Patient := as.character(Patient)]

det[, Group := NA_character_]
det[Treatment == "SEB", Group := "Indirect"]
det[mapply(function(p, t) !is.na(direct_sag[p]) && direct_sag[p] == t,
           Patient, Treatment), Group := "Direct"]
det <- det[!is.na(Group)]

det_summ <- det[, .(DetRate = mean(DetRate, na.rm = TRUE) * 100),
                by = .(Group, Timepoint, gene = Gene)]

# ==============================================================================
# 3. merge log2FC + detection rate
# ==============================================================================
plot_df <- merge(deg, det_summ,
                 by = c("Group","Timepoint","gene"), all = TRUE)
plot_df <- plot_df[!is.na(log2FC) & !is.na(DetRate)]

plot_df[, gene      := factor(gene,      levels = rev(suppressive_markers))]  # first marker on TOP
plot_df[, Group     := factor(Group,     levels = c("Indirect","Direct"))]    # Indirect LEFT, Direct RIGHT
plot_df[, Timepoint := factor(Timepoint, levels = timepoints)]

# fixed symmetric fill limits
lfc_lim <- 4

write.csv(plot_df, file.path(OUT_DIR, "suppressive_dotplot_alltp.csv"),
          row.names = FALSE)

# ==============================================================================
# 4. plot
# ==============================================================================
p <- ggplot(plot_df,
            aes(x = Timepoint, y = gene,
                size = DetRate, fill = log2FC)) +
  geom_point(shape = 21, stroke = 0.3, colour = "grey30") +
  facet_grid(. ~ Group) +
  scale_fill_gradient2(
    low      = "#2166AC",
    mid      = "#F7F7F7",
    high     = "#B2182B",
    midpoint = 0,
    limits   = c(-lfc_lim, lfc_lim),
    oob      = squish,
    name     = expression(log[2]~FC)
  ) +
  scale_size(
    range   = c(0.8, 7),
    limits  = c(0, 80),
    breaks  = c(10, 20, 40, 60),
    labels  = c("10", "20", "40", "\u226560"),
    name    = "% detected"
  ) +
  guides(
    fill = guide_colourbar(order = 1,
                           barheight = unit(2.4, "cm"),
                           barwidth  = unit(6, "pt")),
    size = guide_legend(order = 2, ncol = 1)
  ) +
  labs(x = NULL, y = NULL,
       title = "Suppressive markers (DESeq2) across timepoints") +
  theme_classic(base_size = 10) +
  theme(
    axis.line   = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks  = element_line(linewidth = 0.3, colour = "black"),
    axis.text.x = element_text(size = 9, colour = "black",
                               angle = 45, hjust = 1),
    axis.text.y = element_text(size = 9, face = "italic", colour = "black"),
    strip.background = element_blank(),
    strip.text.x     = element_text(face = "bold", size = 11, colour = "black"),
    panel.spacing.x  = unit(2, "mm"),
    plot.title  = element_text(size = 11, face = "bold"),
    legend.box.spacing = unit(2, "pt"),
    legend.text  = element_text(size = 8),
    legend.title = element_text(size = 9),
    plot.margin  = margin(4, 4, 4, 4)
  )

# ==============================================================================
# 5. save
# ==============================================================================
pdf_w <- 0.28 * length(timepoints) * 2 + 1.5
pdf_h <- 0.22 * length(unique(plot_df$gene)) + 1.2

ggsave(file.path(OUT_DIR, "suppressive_dotplot_alltp_geneY.pdf"),
       p, width = pdf_w, height = pdf_h, device = cairo_pdf)

cat(sprintf("\nSaved: %s (%.1f x %.1f in, %d genes x %d TPs)\n",
            file.path(OUT_DIR, "suppressive_dotplot_alltp_geneY.pdf"),
            pdf_w, pdf_h, length(unique(plot_df$gene)), length(timepoints)))
cat("===== DONE =====\n")
