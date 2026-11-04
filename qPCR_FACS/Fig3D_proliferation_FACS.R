# ==============================================================================
# Figure 3D (flow cytometry)
# Proliferation (%) of malignant T cells from 8 CTCL patients after PBS,
# non-target SAg or direct (target) SAg stimulation; paired Wilcoxon test
# Target vs Non-target. Input values are given below (no data files needed).
# ==============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(ggsignif)

outdir <- "results/qPCR_FACS"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

df_raw <- data.frame(
  patient = c("CTCL21","CTCL16","CTCL39","CTCL2","CTCL33",
              "CTCL15","CTCL37","CTCL32"),
  group   = c("TRBV20-1","TRBV20-1","TRBV20-1","TRBV20-1","TRBV20-1",
              "TRBV7-9","TRBV7-9","TRBV7-9"),
  PBS       = c(8.76, 0.19, 0.77, 0.058, 0,    0.41, 0.18, 27.1),
  NonTarget = c(13.1, 0.99, 2.74, 0.058, 13.7, 5.64, 2.93, 15.6),
  Target    = c(88.8, 25.4, 69.1, 42.2,  51.3, 33.4, 60.2, 94.8)
)

# paired Wilcoxon, see number in console
print(wilcox.test(df_raw$Target, df_raw$NonTarget, paired = TRUE, exact = FALSE))

df_plot <- df_raw %>%
  pivot_longer(cols = c(PBS, NonTarget, Target),
               names_to = "condition", values_to = "proliferation") %>%
  mutate(
    condition = factor(condition, levels = c("PBS","NonTarget","Target")),
    patient   = factor(patient, levels = c("CTCL21","CTCL16","CTCL39","CTCL2","CTCL33",
                                           "CTCL15","CTCL37","CTCL32"))
  )

patient_colors <- c(
  "CTCL21" = "#004D40",
  "CTCL16" = "#00695C",
  "CTCL39" = "#00897B",
  "CTCL2"  = "#26A69A",
  "CTCL33" = "#80CBC4",
  "CTCL15" = "#B71C1C",
  "CTCL37" = "#E64A19",
  "CTCL32" = "#FF8A65"
)
patient_shapes <- c(
  "CTCL21"=21,"CTCL16"=24,"CTCL39"=22,"CTCL2"=23,"CTCL33"=25,
  "CTCL15"=21,"CTCL37"=24,"CTCL32"=22
)
patient_linetype <- c(
  "CTCL21"="solid","CTCL16"="solid","CTCL39"="solid","CTCL2"="solid","CTCL33"="solid",
  "CTCL15"="42","CTCL37"="42","CTCL32"="42"
)
legend_labels <- c(
  "CTCL21" = "CTCL21  (TRBV20-1, TSST)",
  "CTCL16" = "CTCL16  (TRBV20-1, TSST)",
  "CTCL39" = "CTCL39  (TRBV20-1, TSST)",
  "CTCL2"  = "CTCL2   (TRBV20-1, TSST)",
  "CTCL33" = "CTCL33  (TRBV20-1, TSST)",
  "CTCL15" = "CTCL15  (TRBV7-9, SEA)",
  "CTCL37" = "CTCL37  (TRBV7-9, SEA)",
  "CTCL32" = "CTCL32  (TRBV7-9, SEA)"
)

mean_df <- df_plot %>%
  group_by(condition) %>%
  summarise(mean_val = mean(proliferation), .groups = "drop") %>%
  mutate(cond_num = as.numeric(condition))

p <- ggplot(df_plot, aes(x = condition, y = proliferation)) +
  geom_segment(
    data = mean_df,
    aes(x = cond_num - 0.18, xend = cond_num + 0.18,
        y = mean_val, yend = mean_val),
    inherit.aes = FALSE,
    linewidth = 1.1, color = "grey20"
  ) +
  geom_line(
    aes(group = patient, color = patient, linetype = patient),
    linewidth = 0.9, alpha = 0.92
  ) +
  geom_point(
    aes(group = patient, fill = patient, shape = patient),
    color = "white", size = 4.2, stroke = 1.2
  ) +
  geom_point(
    aes(group = patient, color = patient, fill = patient, shape = patient),
    size = 4.2, stroke = 0.35
  ) +
  geom_signif(
    comparisons = list(c("NonTarget","Target")),
    test = "wilcox.test",
    test.args = list(paired = TRUE, exact = FALSE),
    map_signif_level = FALSE,
    y_position = 99,
    tip_length = 0.015,
    textsize = 3.5,
    vjust = -0.3
  ) +
  scale_color_manual(values = patient_colors, labels = legend_labels) +
  scale_fill_manual(values  = patient_colors, labels = legend_labels) +
  scale_shape_manual(values = patient_shapes, labels = legend_labels) +
  scale_linetype_manual(values = patient_linetype, labels = legend_labels) +
  scale_x_discrete(
    labels = c("PBS"="PBS","NonTarget"="Non-target\nSAg","Target"="Direct\nSAg")
  ) +
  scale_y_continuous(
    limits = c(-2, 110),
    breaks = c(0, 25, 50, 75, 100),
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  labs(x = NULL, y = "Proliferation (%)") +
  guides(
    color = guide_legend(
      title = "Patient",
      override.aes = list(
        linetype  = c("solid","solid","solid","solid","solid","42","42","42"),
        shape     = c(16, 17, 15, 18, 25, 16, 17, 15),
        linewidth = 0.8,
        size      = 2.8,
        fill      = unname(patient_colors)
      )
    ),
    linetype = "none", fill = "none", shape = "none"
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.background   = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.line          = element_line(color = "black", linewidth = 0.5),
    axis.ticks         = element_line(color = "black", linewidth = 0.4),
    axis.ticks.length  = unit(3, "pt"),
    axis.text          = element_text(color = "black", size = 10),
    axis.text.x        = element_text(margin = margin(t = 4), lineheight = 1.2),
    axis.title.y       = element_text(margin = margin(r = 6), size = 11, color = "black"),
    legend.position      = c(0.01, 0.99),
    legend.justification = c(0, 1),
    legend.background    = element_rect(fill = "white", color = NA),
    legend.key           = element_rect(fill = "white", color = NA),
    legend.key.width     = unit(1, "cm"),
    legend.key.size      = unit(0.4, "cm"),
    legend.text          = element_text(size = 7, color = "black"),
    legend.title         = element_text(size = 8, face = "bold", color = "black"),
    legend.spacing.y     = unit(0.5, "mm"),
    plot.margin          = margin(12, 16, 8, 8)
  )

ggsave(file.path(outdir, "proliferation_8patient.pdf"),
       p, width = 5.5, height = 4.5, useDingbats = FALSE)
ggsave(file.path(outdir, "proliferation_8patient.png"),
       p, width = 5.5, height = 4.5, dpi = 300, bg = "white")
