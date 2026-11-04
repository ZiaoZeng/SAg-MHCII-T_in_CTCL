# ==============================================================================
# Detection rate of a single gene (default MKI67) per patient,
# Direct vs Indirect stimulation, across timepoints
# ==============================================================================

suppressMessages({
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(ggnewscale)
})

source("scripts/00_config.R")

DODGE_W <- 0.7

# ==============================================================================
# PARAMETERS
# ==============================================================================
patients    <- c("ZZ_P15","ZZ_P37","ZZ_P21","ZZ_P39")
direct_sag  <- c(ZZ_P15="SEA", ZZ_P37="SEA", ZZ_P21="TSST-1", ZZ_P39="TSST-1")
timepoints  <- c("2h","4h","24h","72h","144h")
outdir      <- file.path(FIG_DIR, "MKI67_detrate")
GENE        <- "MKI67"   # ← CHANGE to any gene

pat_colors <- c(
  ZZ_P15="#4A148C", 
  ZZ_P37="#BA68C8", 
  ZZ_P21="#E65100", 
  ZZ_P39="#FFB74D"  
)
pat_labels <- c(
  ZZ_P15 = "P15 (TRBV7-9)",
  ZZ_P37 = "P37 (TRBV7-9)",
  ZZ_P21 = "P21 (TRBV20-1)",
  ZZ_P39 = "P39 (TRBV20-1)"
)

# ==============================================================================
# LOAD DATA & COMPUTE DETECTION RATE
# ==============================================================================
cat("Loading data...\n")
det_rows <- list()

for (pat in patients) {
  base    <- file.path(SCE_DIR, pat)
  sce     <- readRDS(file.path(base, "sce/CB_RNA.rds"))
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
  
  if (!GENE %in% rownames(sce)) {
    cat("WARNING:", GENE, "not found in", pat, "\n")
    next
  }
  
  cnt <- as.numeric(counts(sce)[GENE, ])
  
  for (tg in c("PBS","Direct","Indirect")) {
    for (tp in timepoints) {
      idx <- sce$TreatGroup == tg & sce$Time == tp
      if (sum(idx) < 10) next
      det_rows[[length(det_rows)+1]] <- data.frame(
        Patient   = pat,
        Treatment = tg,
        Timepoint = tp,
        DetRate   = mean(cnt[idx] > 0),
        N_cells   = sum(idx),
        stringsAsFactors = FALSE)
    }
  }
  rm(sce); gc()
  cat(" ", pat, "done\n")
}

dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

det_df <- do.call(rbind, det_rows) %>%
  mutate(
    Timepoint = factor(Timepoint, levels=timepoints),
    Treatment = factor(Treatment, levels=c("PBS","Direct","Indirect")),
    Patient   = factor(Patient,   levels=patients)
  )

# Mean across patients per (Treatment x Timepoint)
mean_df <- det_df %>%
  group_by(Treatment, Timepoint) %>%
  summarise(Mean_DetRate=mean(DetRate, na.rm=TRUE), .groups="drop")

write.csv(det_df, file.path(outdir, paste0(GENE, "_raw_detrate.csv")),
          row.names=FALSE)

# ==============================================================================
# PLOT — dodged boxplot, ADT-style (single gene, no facet)
# ==============================================================================
cat("Plotting...\n")

plot_df <- det_df %>%
  filter(Treatment %in% c("Direct","Indirect")) %>%
  mutate(Treatment = factor(Treatment, levels=c("Indirect","Direct")))

pd <- position_dodge(width=DODGE_W)

p <- ggplot() +
  
  geom_boxplot(data=plot_df,
               aes(x=Timepoint, y=DetRate,
                   group=interaction(Timepoint, Treatment),
                   fill=Treatment),
               position=pd,
               width=0.55, linewidth=0.4,
               color="black",
               alpha=0.45,
               outlier.shape=NA) +
  
  scale_fill_manual(values=c(Indirect="#9FB8DA", Direct="#E8A0A0"),
                    name="Treatment (box)") +
  
  ggnewscale::new_scale_fill() +
  
  geom_point(data=plot_df,
             aes(x=Timepoint, y=DetRate,
                 fill=Patient,
                 color=Patient,   # outline colour = fill colour
                 shape=Treatment,
                 group=interaction(Patient, Treatment)),
             position=position_jitterdodge(jitter.width=0.15,
                                           dodge.width=DODGE_W,
                                           seed=42),
             size=2, stroke=0.1, alpha=0.9) + # small stroke to avoid jagged edges
  
  scale_fill_manual( values=pat_colors, labels=pat_labels, name="Patient") +
  scale_color_manual(values=pat_colors, guide="none") + # same colours for outline, legend hidden
  scale_shape_manual(values=c(Direct=21, Indirect=24), name="Treatment") +
  
  
  labs(
    x        = "Timepoint",
    y        = paste0(GENE, " detection rate"),
    title    = paste0(GENE, " detection rate (Direct vs Indirect)"),
    subtitle = "Box = 4 patients per Treatment | Dots = individual patients | Circle=Direct, Triangle=Indirect"
  ) +
  guides(
    fill  = guide_legend(override.aes=list(shape=21, size=3.5,
                                           color="black", stroke=0.4)),
    shape = guide_legend(override.aes=list(fill="grey60", size=3.5,
                                           color="black", stroke=0.4))
  ) +
  theme_bw(base_size=14) +
  theme(
    axis.text.x      = element_text(angle=45, hjust=1, color="black", size=12),
    axis.text.y      = element_text(color="black", size=11),
    axis.title       = element_text(face="bold", size=13),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color="grey92", linewidth=0.3),
    panel.border     = element_rect(color="black", linewidth=0.5),
    legend.position  = "bottom",
    legend.box       = "horizontal",
    legend.title     = element_text(face="bold", size=13),
    legend.text      = element_text(size=12),
    legend.key.size  = unit(0.55, "cm"),
    plot.title       = element_text(face="bold", size=16, hjust=0.5),
    plot.subtitle    = element_text(size=11, hjust=0.5, color="grey40"),
    plot.margin      = margin(8, 8, 8, 8)
  )

pdf_path <- file.path(outdir,
                      paste0(GENE, "_detrate_dodged_v4.pdf"))

cairo_pdf(pdf_path, width=8, height=7)
print(p)
dev.off()
cat("Saved:", basename(pdf_path), "\n")

cat("\n===== DONE =====\n")