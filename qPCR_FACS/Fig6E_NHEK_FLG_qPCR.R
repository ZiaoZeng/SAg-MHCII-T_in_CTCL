# ==============================================================================
# Figure 6E (qPCR)
# NHEK keratinocytes: relative expression of FLG, FLG2, LOR and KRT14 after
# SEB or TSST-1 (3 replicates, normalised to control = 1). One-sample t-test
# on log2 fold change vs 0, Holm-adjusted within gene.
# Input values are given below (no data files needed).
# ==============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)

outdir <- "results/qPCR_FACS"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---- data ----
df <- data.frame(
  gene = c("FLG","FLG2","LOR","KRT14"),
  Ctrl_1 = c(1,1,1,1),
  Ctrl_2 = c(1,1,1,1),
  Ctrl_3 = c(1,1,1,1),
  SEB_1  = c(0.394109018, 0.419477887, 0.341510064, 1.03049202),
  SEB_2  = c(0.425333580, 0.656712278, 0.549681057, 1.066832243),
  SEB_3  = c(0.570381858, 0.708742434, 0.481853559, 1.205807828),
  TSST_1 = c(0.291856951, 0.353553391, 0.339935593, 0.872564288),
  TSST_2 = c(0.248273124, 0.469761375, 0.959264119, 1.277508892),
  TSST_3 = c(0.337587487, 0.684600064, 0.644685154, 1.081724666)
)

# ---- long shape ----
long <- df %>%
  pivot_longer(-gene, names_to = "sample", values_to = "expr") %>%
  mutate(treatment = factor(sub("_[0-9]+$", "", sample),
                            levels = c("Ctrl","SEB","TSST")))

# ---- mean + SD ----
summ <- long %>%
  group_by(gene, treatment) %>%
  summarise(mean = mean(expr), sd = sd(expr), .groups = "drop")

# ---- stats: one-sample t-test on log2 FC vs 0, Holm-adjusted within gene ----
stats <- long %>%
  filter(treatment != "Ctrl") %>%
  group_by(gene, treatment) %>%
  summarise(p_raw = t.test(log2(expr), mu = 0)$p.value, .groups = "drop") %>%
  group_by(gene) %>%
  mutate(p = p.adjust(p_raw, method = "holm")) %>%
  ungroup() %>%
  arrange(gene, treatment)

print(stats)
write.csv(stats, file.path(outdir, "ttest_pvalues.csv"), row.names = FALSE)

# ---- p value text ----
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001",
                            paste0("p = ", formatC(p, format = "f", digits = 3)))

# ---- colorblind-safe palette (Okabe-Ito) ----
cb_pal <- c("Ctrl" = "grey70", "SEB" = "#0072B2", "TSST" = "#E69F00")

# ---- one PDF each gene ----
for (g in c("FLG","FLG2","LOR","KRT14")) {
  d   <- filter(summ, gene == g)
  s   <- filter(stats, gene == g)          # order: SEB, TSST
  top <- max(d$mean + d$sd)
  
  br <- data.frame(
    x    = 1,
    xend = c(2, 3),                        # Ctrl-SEB, Ctrl-TSST
    y    = top * c(1.08, 1.24),
    lab  = fmt_p(s$p)
  )
  
  p <- ggplot(d, aes(treatment, mean, fill = treatment)) +
    geom_col(width = 0.6, colour = "black") +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.2) +
    geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.5) +
    geom_text(data = br, aes(x = (x + xend) / 2, y = y, label = lab),
              inherit.aes = FALSE, vjust = -0.4, size = 3.5) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    scale_fill_manual(values = cb_pal) +
    labs(title = g, x = NULL, y = "Relative expression") +
    theme_classic(base_size = 14) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold.italic", hjust = 0.5))
  
  ggsave(file.path(outdir, paste0(g, "_barplot.pdf")), p,
         width = 3.5, height = 4, device = cairo_pdf)
}
