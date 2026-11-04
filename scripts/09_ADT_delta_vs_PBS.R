# ==============================================================================
# Surface protein (CITE-seq ADT) change vs PBS, Direct vs Indirect stimulation,
# per patient across timepoints (malignant cells)
# ==============================================================================

suppressMessages({
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(ggnewscale)
})

# ==============================================================================
# PARAMETERS
# ==============================================================================
patients   <- c("ZZ_P15","ZZ_P37","ZZ_P21","ZZ_P39")
direct_sag <- c(ZZ_P15="SEA", ZZ_P37="SEA", ZZ_P21="TSST-1", ZZ_P39="TSST-1")
timepoints <- c("2h","4h","24h","72h","144h")
source("scripts/00_config.R")
outdir     <- file.path(FIG_DIR, "ADT")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

TARGET_MARKERS <- c("ADT_CD71","ADT_CD69","ADT_CD25","ADT_CD70","ADT_CD134",
                    "ADT_CD223","ADT_CD38","ADT_CD154","ADT_CD194","ADT_TIGIT")
MARKER_LABELS  <- gsub("ADT_","",TARGET_MARKERS)

pat_colors <- c(
  ZZ_P15="#4A148C",
  ZZ_P37="#BA68C8",
  ZZ_P21="#E65100",
  ZZ_P39="#FFB74D" 
)
pat_labels <- c(
  ZZ_P15="P15 (TRBV7-9)",  ZZ_P37="P37 (TRBV7-9)",
  ZZ_P21="P21 (TRBV20-1)", ZZ_P39="P39 (TRBV20-1)"
)

# dodge width — used for crossbar, line, point all the same so they align
DODGE_W <- 0.7

# ==============================================================================
# LOAD + COMPUTE MEAN log1p
# ==============================================================================
cat("Loading CB_ADT...\n")
expr_rows <- list()

for (pat in patients) {
  cat(" ", pat, "\n")
  base    <- file.path(SCE_DIR, pat)
  sce     <- readRDS(file.path(base, "sce/CB_ADT.rds"))
  coldata <- readRDS(file.path(base, "coldata.rds"))
  colData(sce) <- coldata
  
  keep <- as.character(sce$Malignant) == "Malignant" &
    sce$doublet == FALSE &
    !is.na(sce$Time) & !is.na(sce$Treatment)
  sce  <- sce[, keep]
  
  sce$Treatment <- as.character(sce$Treatment)
  sce$Treatment[sce$Treatment == "TSST"] <- "TSST-1"
  
  direct <- direct_sag[pat]
  sce$TreatGroup <- NA_character_
  sce$TreatGroup[sce$Treatment == "PBS"]    <- "PBS"
  sce$TreatGroup[sce$Treatment == direct]   <- "Direct"
  sce$TreatGroup[sce$Treatment == "SEB"]    <- "Indirect"
  sce <- sce[, !is.na(sce$TreatGroup)]
  sce$Time <- as.character(sce$Time)
  sce <- sce[, sce$Time %in% timepoints]
  
  markers_use <- TARGET_MARKERS[TARGET_MARKERS %in% rownames(sce)]
  if (length(markers_use)==0) {
    warning("No target markers found for ", pat); next
  }
  missing_m <- setdiff(TARGET_MARKERS, rownames(sce))
  if (length(missing_m)) cat("    missing:", paste(missing_m, collapse=", "), "\n")
  cnt <- counts(sce)[markers_use, , drop=FALSE]
  
  for (tg in c("PBS","Direct","Indirect")) {
    for (tp in timepoints) {
      idx <- sce$TreatGroup==tg & sce$Time==tp
      if (sum(idx) < 5) next
      sub <- cnt[, idx, drop=FALSE]
      for (m in markers_use) {
        expr_rows[[length(expr_rows)+1]] <- data.frame(
          Patient   = pat, Marker=m, Treatment=tg, Timepoint=tp,
          Mean_log1p= mean(log1p(as.numeric(sub[m,]))),
          N_cells   = sum(idx), stringsAsFactors=FALSE)
      }
    }
  }
  rm(sce, cnt); gc()
}

expr_df <- do.call(rbind, expr_rows)

# ==============================================================================
# DELTA vs PBS
# ==============================================================================
pbs_df <- expr_df %>%
  filter(Treatment=="PBS") %>%
  dplyr::select(Patient, Marker, Timepoint, PBS_Expr=Mean_log1p)

delta_df <- expr_df %>%
  filter(Treatment!="PBS") %>%
  left_join(pbs_df, by=c("Patient","Marker","Timepoint")) %>%
  mutate(
    Delta        = Mean_log1p - PBS_Expr,
    Timepoint    = factor(Timepoint, levels=timepoints),
    Treatment    = factor(Treatment, levels=c("Indirect","Direct")),
    Patient      = factor(Patient,   levels=patients),
    Marker_clean = factor(gsub("ADT_","",Marker), levels=MARKER_LABELS)
  ) %>%
  filter(!is.na(Delta))

mean_df <- delta_df %>%
  group_by(Marker_clean, Treatment, Timepoint) %>%
  summarise(Mean_Delta=mean(Delta, na.rm=TRUE), .groups="drop")

write.csv(delta_df,
          file.path(outdir, "ADT_delta_expression_v4.csv"),
          row.names=FALSE)

# ==============================================================================
# PLOT — dodged crossbar, facet_wrap 2 x 5
# ==============================================================================
cat("Plotting...\n")

pd <- position_dodge(width=DODGE_W)

p <- ggplot() +
  geom_hline(yintercept=0, linetype="dashed",
             color="grey55", linewidth=0.35) +
  
  # boxplot per Treatment, dodged at each Timepoint — colored by Treatment
  geom_boxplot(data=delta_df,
               aes(x=Timepoint, y=Delta,
                   group=interaction(Timepoint, Treatment),
                   fill=Treatment),
               position=pd,
               width=0.55, linewidth=0.4,
               color="black",
               alpha=0.45,
               outlier.shape=NA,
               show.legend=FALSE) +
  
  scale_fill_manual(values=c(Indirect="#9FB8DA", Direct="#E8A0A0"),
                    guide="none") +
  
  ggnewscale::new_scale_fill() +
  
  # patient points overlaid on their box
  geom_point(data=delta_df,
             aes(x=Timepoint, y=Delta,
                 fill=Patient,
                 shape=Treatment,
                 group=interaction(Patient, Treatment)),
             position=position_jitterdodge(jitter.width=0.15,
                                           dodge.width=DODGE_W,
                                           seed=42),
             size=3, color="transparent", stroke=0, alpha=0.9) +
  
  scale_fill_manual( values=pat_colors, labels=pat_labels, name="Patient") +
  scale_shape_manual(values=c(Direct=21, Indirect=24), name="Treatment") +
  
  facet_wrap(~ Marker_clean, nrow=5, ncol=2, scales="free_y") +
  
  labs(
    x        = "Timepoint",
    y        = "\u0394 mean log1p(ADT) vs PBS",
    title    = "Surface marker expression: \u0394 vs PBS (Direct vs Indirect)",
    subtitle = "Box = 4 patients per Treatment | Dots = individual patients | Circle=Direct, Triangle=Indirect"
  ) +
  guides(
    fill  = guide_legend(override.aes=list(shape=21, size=3, color="transparent", stroke=0)),
    shape = guide_legend(override.aes=list(fill="grey70", size=3, color="transparent", stroke=0))
  ) +
  theme_bw(base_size=14) +
  theme(
    strip.background = element_rect(fill="grey95", color="black", linewidth=0.6),
    strip.text       = element_text(face="bold", size=15, color="black"),
    axis.text.x      = element_text(angle=45, hjust=1, color="black", size=12),
    axis.text.y      = element_text(color="black", size=11),
    axis.title       = element_text(face="bold", size=13),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color="grey92", linewidth=0.3),
    panel.border     = element_rect(color="black", linewidth=0.5),
    panel.spacing.x  = unit(4, "mm"),
    panel.spacing.y  = unit(4, "mm"),
    legend.position  = "bottom",
    legend.box       = "horizontal",
    legend.title     = element_text(face="bold", size=13),
    legend.text      = element_text(size=12),
    legend.key.size  = unit(0.55, "cm"),
    plot.title       = element_text(face="bold", size=16, hjust=0.5),
    plot.subtitle    = element_text(size=11, hjust=0.5, color="grey40"),
    plot.margin      = margin(8, 8, 8, 8)
  )

cairo_pdf(file.path(outdir, "ADT_delta_dodged_v6.pdf"),
          width=8, height=18)
print(p)
dev.off()

cat("Saved: ADT_delta_dodged_v6.pdf\n")
cat("\n===== DONE =====\n")