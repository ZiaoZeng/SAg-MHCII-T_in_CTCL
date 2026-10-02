#!/usr/bin/env Rscript
# ==============================================================================
# OVERLAP STACKED BAR CHART (all patient)
# Top-down stack: Direct-only, Shared, Indirect-only
# Small segments get leader-line labels off to the right (ggrepel)
# ==============================================================================

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
})

# ==============================================================================
# PATHS / PARAMS
# ==============================================================================
PROJ   <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2"
PB_DIR <- file.path(PROJ, "CB_pseudobulk")
OUTDIR <- file.path(PB_DIR, "overlapstackedbarchart_allpatient")
dir.create(OUTDIR, recursive=TRUE, showWarnings=FALSE)

timepoints <- c("2h","4h","24h","72h","144h")

# ==============================================================================
# LOAD DESeq2 RESULTS (Direct_vs_PBS and Indirect_vs_PBS, per timepoint)
# ==============================================================================
load_res <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors=FALSE) else NULL
}

results_A <- list()
for (tp in timepoints) for (comp in c("Direct","Indirect")) {
  key  <- paste0(comp, "_vs_PBS_", tp)
  path <- file.path(PB_DIR, paste0(comp,"_vs_PBS"), paste0(key, ".csv"))
  results_A[[paste0(comp,"_",tp)]] <- load_res(path)
}

get_up <- function(res, lfc=1, fdr=0.05) {
  if (is.null(res)) return(character(0))
  res %>% filter(!is.na(padj), padj < fdr,
                 log2FoldChange > lfc, baseMean > 20) %>% pull(gene)
}

# ==============================================================================
# BUILD OVERLAP COUNT TABLE
# ==============================================================================
overlap_df <- lapply(timepoints, function(tp) {
  dg <- get_up(results_A[[paste0("Direct_",   tp)]])
  ig <- get_up(results_A[[paste0("Indirect_", tp)]])
  shared       <- intersect(dg, ig)
  direct_only  <- setdiff(dg, ig)
  indirect_only<- setdiff(ig, dg)
  data.frame(
    Timepoint = tp,
    Category  = c("Direct-only", "Shared", "Indirect-only"),
    n         = c(length(direct_only), length(shared), length(indirect_only)),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows() %>%
  mutate(
    Timepoint = factor(Timepoint, levels=timepoints),
    Category  = factor(Category,  levels=c("Direct-only","Shared","Indirect-only"))
  )

# Compute y-center of each stack segment (for label placement)
# ggplot default position_stack puts FIRST factor level on TOP of stack.
# Levels = (Direct-only, Shared, Indirect-only) -> Direct on top, Indirect on bottom.
# So cumulative position from bottom needs reverse factor order.
label_df <- overlap_df %>%
  arrange(Timepoint, desc(Category)) %>%   # bottom -> top of visual stack
  group_by(Timepoint) %>%
  mutate(
    cum_top = cumsum(n),
    y_pos   = cum_top - n/2                # center of each segment
  ) %>%
  ungroup() %>%
  filter(n > 0) %>%
  mutate(inline = n >= 150)

inline_df  <- label_df %>% filter(inline)
outside_df <- label_df %>% filter(!inline) %>%
  mutate(label_n = as.character(n))

# Save underlying numbers
write.csv(overlap_df %>% pivot_wider(names_from=Category, values_from=n),
          file.path(OUTDIR, "overlap_counts.csv"), row.names=FALSE)

# ==============================================================================
# PLOT
# ==============================================================================
cat_colors <- c(
  "Direct-only"   = "#CB181D",
  "Shared"        = "#6A3D9A",
  "Indirect-only" = "#4393C3"
)

p <- ggplot(overlap_df, aes(x=Timepoint, y=n, fill=Category)) +
  geom_bar(stat="identity", color="black", linewidth=0.3, width=0.7) +
  # inline labels (big segments) — white text inside
  geom_text(data=inline_df,
            aes(x=Timepoint, y=y_pos, label=n, color=Category),
            fontface="bold", size=3.3, show.legend=FALSE) +
  scale_color_manual(values=c("Direct-only"="white",
                              "Shared"="white",
                              "Indirect-only"="white")) +
  # outside labels (small segments) — black text with leader line to segment
  geom_text_repel(data=outside_df,
                  aes(x=Timepoint, y=y_pos, label=label_n),
                  nudge_x          = 0.45,
                  direction        = "y",
                  hjust            = 0,
                  size             = 3.2,
                  fontface         = "bold",
                  color            = "black",
                  segment.color    = "grey30",
                  segment.size     = 0.35,
                  min.segment.length = 0,
                  box.padding      = 0.25,
                  point.padding    = 0.1,
                  max.overlaps     = Inf,
                  seed             = 42) +
  scale_fill_manual(values=cat_colors) +
  scale_y_continuous(expand=expansion(mult=c(0, 0.05))) +
  labs(
    title    = "DEG overlap: Direct (cognate) vs Indirect (SEB) \u2014 all patients",
    subtitle = "Upregulated genes per timepoint (padj<0.05, log2FC>1, baseMean>20)",
    x        = "Timepoint",
    y        = "Number of DEGs",
    fill     = "Category"
  ) +
  guides(fill = guide_legend(reverse=TRUE)) +   # legend top->bottom: Direct, Shared, Indirect
  theme_bw(base_size=11) +
  theme(
    plot.title       = element_text(face="bold", hjust=0.5, size=12),
    plot.subtitle    = element_text(hjust=0.5, size=9, color="grey40"),
    axis.text        = element_text(color="black"),
    axis.title       = element_text(face="bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border     = element_rect(color="black", linewidth=0.6),
    legend.position  = "right",
    legend.title     = element_text(face="bold")
  )

out_pdf <- file.path(OUTDIR, "Overlap_stacked_bar_allpatient.pdf")
cairo_pdf(out_pdf, width=6, height=5)
print(p)
dev.off()

cat("Saved:", out_pdf, "\n")
cat("===== DONE =====\n")