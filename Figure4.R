#!/usr/bin/env Rscript
# ============================================================================
# Figure 4 — single-cell transcriptome and surface protein response
#            to direct versus indirect superantigen stimulation.
#
# Each panel below runs inside its own local() block, so the panels can be
# run as one script without their variables colliding. Run from this
# directory, or source the file; SCRIPT_DIR resolves the shared files.
# ============================================================================

SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
})
source(file.path(SCRIPT_DIR, "paper_ids.R"))


# ----------------------------------------------------------------------------
# 4A  UMAP, cell types
# ----------------------------------------------------------------------------
local({
  suppressMessages({
    library(SingleCellExperiment)
    library(ggplot2)
    library(patchwork)
    library(ggrastr)
    library(dplyr)
  })

  outdir <- "/mnt/data/zz/projects/UMAP_5timepoint"
  base   <- "/home/tbb/git/CTCL_SE_direct/data/multisce_donor"
  patients <- c("ZZ_P15", "ZZ_P21", "ZZ_P37", "ZZ_P39")

  # ---- COLORS (from defaults.R) ----
  colors_celltype <- c(
    "Malignant"    = "#EE0000",
    "CD4+ T-cells" = "#107802",
    "CD8+ T-cells" = "#005A8B",
    "NK cells"     = "#6A3D9A",
    "Myeloid cells"= "#6B3000",
    "B-cells"      = "#C79AF8",
    "Erythrocytes" = "#999999",
    "Dying cells"  = "#CCCCCC"
  )

  # ---- LOAD ----
  load_df <- function(pid) {
    message("Loading ", pid, "...")
    cd   <- readRDS(file.path(base, pid, "coldata.rds"))
    umap <- readRDS(file.path(base, pid, "reducedDim", "umap.rds"))

    # build celltype: Malignant overrides cell_type
    celltype <- as.character(cd$cell_type)
    celltype[as.character(cd$Malignant) == "Malignant"] <- "Malignant"

    data.frame(
      UMAP1    = umap[, 1],
      UMAP2    = umap[, 2],
      celltype = celltype,
      doublet  = as.logical(cd$doublet),
      donor    = as.character(cd$donor),
      stringsAsFactors = FALSE
    )
  }

  df_list <- lapply(patients, load_df)
  names(df_list) <- gsub("ZZ_", "", patients)

  # ---- FILTER DOUBLETS ----
  df_list <- lapply(df_list, function(df) df[!df$doublet, ])

  # ---- ONE PANEL PER PATIENT ----
  make_panel <- function(df, donor_name) {

    # shuffle so no cell type always on top
    df <- df[sample(nrow(df)), ]

    ggplot(df, aes(x = UMAP1, y = UMAP2, color = celltype)) +
      rasterize(
        geom_point(size = 0.15, alpha = 0.25),
        dpi = 150) +
      scale_color_manual(values = colors_celltype, name = "Cell type") +
      labs(title = donor_name) +
      guides(color = guide_legend(
        override.aes = list(size = 3, alpha = 1),
        nrow = 4
      )) +
      theme_bw(base_size = 9) +
      theme(
        panel.grid        = element_blank(),
        panel.border      = element_blank(),
        axis.line         = element_line(linewidth = 0.4),
        axis.title        = element_blank(),
        axis.text         = element_blank(),
        axis.ticks        = element_blank(),
        plot.title        = element_text(hjust = 0.5, face = "bold", size = 11),
        legend.position   = "bottom",
        legend.title      = element_blank(),
        legend.text       = element_text(size = 8),
        aspect.ratio      = 1
      )
  }

  plots <- mapply(make_panel, df_list, names(df_list), SIMPLIFY = FALSE)

  # ---- COMBINE ----
  final_plot <- wrap_plots(plots, nrow = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  # ---- SAVE ----
  out_pdf <- file.path(outdir, "umap_celltype_4patients.pdf")
  message("Saving to ", out_pdf)
  cairo_pdf(filename = out_pdf, width = 16, height = 5.5, onefile = TRUE)
  print(final_plot)
  dev.off()

  message("Done!")
  system(paste("ls -lh", out_pdf))
})


# ----------------------------------------------------------------------------
# 4A  UMAP, malignant trajectory
# ----------------------------------------------------------------------------
local({
  suppressMessages({
    library(SingleCellExperiment)
    library(ggplot2)
    library(patchwork)
    library(ggrastr)
    library(dplyr)
    library(scater)
    library(BiocSingular)
  })

  outdir <- "/mnt/data/zz/projects/UMAP_5timepoint"
  base   <- "/home/tbb/git/CTCL_SE_direct/data/multisce_donor"
  patients <- c("ZZ_P15", "ZZ_P21", "ZZ_P37", "ZZ_P39")

  # cognate superantigen per patient
  direct_sag <- c(
    "ZZ_P15" = "SEA",
    "ZZ_P37" = "SEA",
    "ZZ_P21" = "TSST",
    "ZZ_P39" = "TSST"
  )

  # timepoint order
  tp_levels <- c("2h", "4h", "24h", "72h", "144h")

  # colors: warm = direct, cool = indirect
  warm_cols <- c("2h"="#FF4500", "4h"="#FF7F00", "24h"="#FFA500", "72h"="#FFD000", "144h"="#FFD700")
  cool_cols <- c("2h"="#00008B", "4h"="#0000CD", "24h"="#1E90FF", "72h"="#87CEFA", "144h"="#87CEEB")

  # ---- FUNCTION: process one patient ----
  process_patient <- function(pid) {
    message("\n=== ", pid, " ===")
  
    # load CB_ADT + coldata
    adt <- readRDS(file.path(base, pid, "sce", "CB_ADT.rds"))
    cd  <- readRDS(file.path(base, pid, "coldata.rds"))
    colData(adt) <- cd
  
    # filter doublets
    adt <- adt[, adt$doublet == FALSE]
  
    # filter malignant only
    adt <- adt[, as.character(adt$Malignant) == "Malignant"]
    message("Malignant cells: ", ncol(adt))
  
    # fix Treatment: TSST-1 -> TSST
    adt$Treatment <- as.character(adt$Treatment)
    adt$Treatment[grepl("TSST", adt$Treatment)] <- "TSST"
    adt$Time <- as.character(adt$Time)
  
    # remove NA time/treatment
    keep <- !is.na(adt$Time) & !is.na(adt$Treatment) & adt$Time %in% tp_levels
    adt  <- adt[, keep]
    message("After NA filter: ", ncol(adt))
  
    # ---- UMAP on malignant only (CB_ADT) ----
    message("Normalizing...")
    adt <- logNormCounts(adt)
    message("Running PCA...")
    adt <- runPCA(adt, ncomponents = 20, BSPARAM = IrlbaParam())
  
    message("Running UMAP...")
    adt <- runUMAP(adt, dimred = "PCA", n_dimred = 20)
  
    # extract coords
    umap <- reducedDim(adt, "UMAP")
    df <- data.frame(
      UMAP1     = umap[, 1],
      UMAP2     = umap[, 2],
      Treatment = adt$Treatment,
      Time      = factor(adt$Time, levels = tp_levels),
      donor     = pid,
      stringsAsFactors = FALSE
    )
  
    return(df)
  }

  # ---- RUN ALL PATIENTS ----
  df_list <- lapply(patients, process_patient)
  names(df_list) <- gsub("ZZ_", "", patients)

  # ---- SAVE intermediate ----
  saveRDS(df_list, file.path(outdir, "malignant_umap_df_list.rds"))
  message("Saved df_list")

  # ---- MAKE PLOTS ----
  make_panel <- function(df, pid_short) {
  
    pid_full  <- paste0("ZZ_", pid_short)
    direct_tx <- direct_sag[pid_full]
  
    # background: all malignant cells (gray)
    # centroid per treatment x timepoint
    centroids <- df %>%
      group_by(Treatment, Time) %>%
      summarise(UMAP1 = mean(UMAP1), UMAP2 = mean(UMAP2), .groups = "drop") %>%
      mutate(Time = factor(Time, levels = tp_levels)) %>%
      arrange(Treatment, Time)
  
    cent_direct   <- centroids %>% filter(Treatment == direct_tx)
    cent_indirect <- centroids %>% filter(Treatment == "SEB")
  
    # add color columns
    cent_direct$col   <- warm_cols[as.character(cent_direct$Time)]
    cent_indirect$col <- cool_cols[as.character(cent_indirect$Time)]
  
    p <- ggplot() +
      # gray background: all malignant
      rasterize(
        geom_point(data  = df,
                   aes(x = UMAP1, y = UMAP2),
                   color = "#DDDDDD", size = 0.3, alpha = 0.4),
        dpi = 150) +
      # direct trajectory line
      geom_path(data = cent_direct,
                aes(x = UMAP1, y = UMAP2),
                color = "#FF4500", linewidth = 0.8,
                arrow = arrow(type = "closed", length = unit(0.15, "cm"),
                              ends = "last")) +
      # direct points colored by timepoint
      geom_point(data  = cent_direct,
                 aes(x = UMAP1, y = UMAP2, fill = Time),
                 shape = 21, size = 3, color = "white", stroke = 0.5) +
      scale_fill_manual(values = warm_cols, name = "Direct timepoint") +
    
      # indirect trajectory line
      ggnewscale::new_scale_fill() +
      geom_path(data = cent_indirect,
                aes(x = UMAP1, y = UMAP2),
                color = "#00008B", linewidth = 0.8,
                arrow = arrow(type = "closed", length = unit(0.15, "cm"),
                              ends = "last")) +
      geom_point(data  = cent_indirect,
                 aes(x = UMAP1, y = UMAP2, fill = Time),
                 shape = 21, size = 3, color = "white", stroke = 0.5) +
      scale_fill_manual(values = cool_cols, name = "Indirect timepoint") +
    
      # labels on points
      geom_text(data = cent_direct,
                aes(x = UMAP1, y = UMAP2, label = Time),
                size = 2, vjust = -1, color = "#FF4500") +
      geom_text(data = cent_indirect,
                aes(x = UMAP1, y = UMAP2, label = Time),
                size = 2, vjust = -1, color = "#00008B") +
    
      labs(title = paste0(pid_short, 
                          " (Direct=", direct_tx, ", Indirect=SEB)")) +
      theme_bw(base_size = 9) +
      theme(
        panel.grid      = element_blank(),
        panel.border    = element_blank(),
        axis.line       = element_line(linewidth = 0.3),
        axis.title      = element_blank(),
        axis.text       = element_blank(),
        axis.ticks      = element_blank(),
        plot.title      = element_text(hjust = 0.5, face = "bold", size = 9),
        aspect.ratio    = 1,
        legend.position = "bottom",
        legend.text     = element_text(size = 7)
      )
  
    return(p)
  }

  # ---- BUILD ALL 4 PANELS ----
  message("Making plots...")
  plots <- mapply(make_panel, df_list, names(df_list), SIMPLIFY = FALSE)

  final_plot <- wrap_plots(plots, nrow = 1) +
    plot_annotation(
      title = "Malignant cell trajectory: Direct vs Indirect superantigen stimulation",
      theme = theme(plot.title = element_text(size = 11, hjust = 0.5))
    )

  # ---- SAVE ----
  out_pdf <- file.path(outdir, "umap_malignant_trajectory.pdf")
  message("Saving to ", out_pdf)
  cairo_pdf(filename = out_pdf, width = 18, height = 5.5, onefile = TRUE)
  print(final_plot)
  dev.off()

  message("Done!")
  system(paste("ls -lh", out_pdf))
})


# ----------------------------------------------------------------------------
# 4B  MKI67 detection rate
# ----------------------------------------------------------------------------
local({
  suppressMessages({
    library(SingleCellExperiment)
    library(ggplot2)
    library(dplyr)
    library(ggnewscale)
  })

  DODGE_W <- 0.7

  # ==============================================================================
  # PARAMETERS
  # ==============================================================================
  patients    <- c("ZZ_P15","ZZ_P37","ZZ_P21","ZZ_P39")
  direct_sag  <- c(ZZ_P15="SEA", ZZ_P37="SEA", ZZ_P21="TSST-1", ZZ_P39="TSST-1")
  timepoints  <- c("2h","4h","24h","72h","144h")
  outdir      <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2/CB_pseudobulk/MKI67detrate"
  GENE        <- "MKI67"   # ← CHANGE to any gene

  pat_colors <- c(
    ZZ_P15="#4A148C", 
    ZZ_P37="#BA68C8", 
    ZZ_P21="#E65100", 
    ZZ_P39="#FFB74D"  
  )
  # Published numbering, see paper_ids.R (the panel was relabelled by hand
  # until now). Everything else on this panel is as submitted.
  pat_labels <- c(
    ZZ_P15 = "CTCL15 (TRBV7-9)",
    ZZ_P37 = "CTCL21 (TRBV7-9)",
    ZZ_P21 = "CTCL9 (TRBV20-1)",
    ZZ_P39 = "CTCL8 (TRBV20-1)"
  )

  # ==============================================================================
  # LOAD DATA & COMPUTE DETECTION RATE
  # ==============================================================================
  cat("Loading data...\n")
  det_rows <- list()

  for (pat in patients) {
    base    <- paste0("/mnt/data/zz/data/multisce/", pat)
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
                   color=Patient,   # 新增：将边框颜色与填充颜色统一映射
                   shape=Treatment,
                   group=interaction(Patient, Treatment)),
               position=position_jitterdodge(jitter.width=0.15,
                                             dodge.width=DODGE_W,
                                             seed=42),
               size=2, stroke=0.1, alpha=0.9) + # 去掉 color="black"，保留微小 stroke 防锯齿
  
    scale_fill_manual( values=pat_colors, labels=pat_labels, name="Patient") +
    scale_color_manual(values=pat_colors, guide="none") + # 新增：为边框应用相同的配色，并隐藏图例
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
})


# ----------------------------------------------------------------------------
# 4C  Up- and downregulated gene counts
# ----------------------------------------------------------------------------
local({
  # ==============================================================================
  # DIRECT vs INDIRECT DEG BIDIRECTIONAL BAR CHART (all patients)
  # Up-regulated DEGs above zero, down-regulated below; Indirect bar left of Direct
  # ==============================================================================

  suppressMessages({
    library(ggplot2)
    library(dplyr)
    library(tidyr)
  })

  PROJ   <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2"
  PB_DIR <- file.path(PROJ, "CB_pseudobulk")
  OUTDIR <- file.path(PB_DIR, "overlapstackedbarchart_allpatient")

  timepoints <- c("2h","4h","24h","72h","144h")
  LFC <- 1; FDR <- 0.05; MIN_BASEMEAN <- 20

  # Bar order within each timepoint (left -> right)
  CAT_ORDER  <- c("Indirect", "Direct")
  cat_colors <- c(Direct = "#CB181D", Indirect = "#4393C3")

  # ==============================================================================
  # COUNT UP / DOWN DEGs
  # ==============================================================================
  count_degs <- function(comp, tp) {
    path <- file.path(PB_DIR, paste0(comp, "_vs_PBS"),
                      paste0(comp, "_vs_PBS_", tp, ".csv"))
    if (!file.exists(path)) return(c(up = 0, down = 0))
    res <- read.csv(path, stringsAsFactors = FALSE) %>%
      filter(!is.na(padj), padj < FDR, baseMean > MIN_BASEMEAN)
    c(up = sum(res$log2FoldChange > LFC), down = sum(res$log2FoldChange < -LFC))
  }

  count_df <- expand.grid(Timepoint = timepoints, Category = c("Direct", "Indirect"),
                          stringsAsFactors = FALSE) %>%
    rowwise() %>%
    mutate(cnt = list(count_degs(Category, Timepoint)),
           Up = cnt[["up"]], Down = cnt[["down"]]) %>%
    ungroup() %>% select(-cnt)

  write.csv(count_df %>%
              pivot_wider(names_from = Category, values_from = c(Up, Down),
                          names_glue = "{Category}_{.value}") %>%
              select(Timepoint, Direct_Up, Indirect_Up, Direct_Down, Indirect_Down) %>%
              arrange(match(Timepoint, timepoints)),
            file.path(OUTDIR, "direct_indirect_counts_up_down.csv"), row.names = FALSE)

  plot_df <- count_df %>%
    pivot_longer(c(Up, Down), names_to = "Direction", values_to = "n") %>%
    mutate(y         = ifelse(Direction == "Up", n, -n),
           Timepoint = factor(Timepoint, levels = timepoints),
           Category  = factor(Category,  levels = CAT_ORDER))

  # ==============================================================================
  # PLOT
  # ==============================================================================
  dodge <- position_dodge(width = 0.8)
  ymax  <- max(plot_df$n[plot_df$Direction == "Up"])
  ymin  <- max(plot_df$n[plot_df$Direction == "Down"])
  brks  <- pretty(c(-ymin, ymax))

  p <- ggplot(plot_df, aes(x = Timepoint, y = y, fill = Category)) +
    geom_col(position = dodge, color = "black", linewidth = 0.3, width = 0.75) +
    geom_hline(yintercept = 0, linewidth = 0.5) +
    geom_text(data = filter(plot_df, Direction == "Up"),
              aes(label = n), position = dodge, vjust = -0.4,
              size = 5.5, fontface = "bold") +
    geom_text(data = filter(plot_df, Direction == "Down"),
              aes(label = n), position = dodge, vjust = 1.3,
              size = 5.5, fontface = "bold") +
    # Up / Down arrow annotation to the left of the first timepoint
    annotate("segment", x = 0.1, xend = 0.1, y = 0, yend = ymax,
             arrow = arrow(length = unit(0.15, "cm"), type = "closed"), linewidth = 0.4) +
    annotate("segment", x = 0.1, xend = 0.1, y = 0, yend = -ymin,
             arrow = arrow(length = unit(0.15, "cm"), type = "closed"), linewidth = 0.4) +
    annotate("text", x = -0.05, y = ymax / 2,  label = "Up",   angle = 90,
             fontface = "bold", size = 5.5) +
    annotate("text", x = -0.05, y = -ymin / 2, label = "Down", angle = 90,
             fontface = "bold", size = 5.5) +
    scale_fill_manual(values = cat_colors, breaks = CAT_ORDER) +
    scale_x_discrete(expand = expansion(add = c(1.3, 0.6))) +
    scale_y_continuous(breaks = brks, labels = abs(brks),
                       expand = expansion(mult = c(0.12, 0.12))) +
    labs(title = "Differentially expressed genes:\nDirect vs Indirect — all patients",
         x = "Timepoint", y = "Number of DEGs", fill = NULL) +
    theme_bw(base_size = 18) +
    theme(
      plot.title         = element_text(face = "bold", hjust = 0.5, size = 19),
      axis.text          = element_text(color = "black", size = 17),
      axis.title         = element_text(face = "bold", size = 18),
      legend.text        = element_text(size = 17),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.border       = element_rect(color = "black", linewidth = 0.6),
      legend.position    = "top"
    )

  out_pdf <- file.path(OUTDIR, "Direct_Indirect_bidirectional_bar_allpatient.pdf")
  cairo_pdf(out_pdf, width = 6.5, height = 6)
  print(p)
  dev.off()
  cat("Saved:", out_pdf, "\n")
})


# ----------------------------------------------------------------------------
# 4D  Volcano plots
# ----------------------------------------------------------------------------
local({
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
})


# ----------------------------------------------------------------------------
# 4E  Heatmap of the top DEGs
# ----------------------------------------------------------------------------
local({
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
})


# ----------------------------------------------------------------------------
# 4F  ADT activation markers
# ----------------------------------------------------------------------------
local({
  # ==============================================================================
  # Figure 4F exactly as published — the three classical activation markers
  # (CD71, CD69, CD25) on malignant T cells, delta mean log1p(ADT) vs the
  # patient's own PBS control.
  #
  # Why this script exists
  # ----------------------
  # run_adt_v6.R (= repo scripts/09_ADT_delta_vs_PBS.R) computes and plots TEN
  # markers. For the paper the panel was cut down to three in Illustrator and the
  # patient labels were changed from the internal P-numbers to the paper CTCL
  # numbers by hand, so no script in the repository reproduced the submitted
  # panel. This one does, and it recomputes nothing: it reads the delta values
  # that run_adt_v6.R already wrote to ADT_delta_expression_v4.csv, so the numbers
  # are identical to the published figure by construction.
  #
  # The remaining seven markers are not discarded — CD70, CD134 (OX40), CD223
  # (LAG-3) and TIGIT are Figure 6A; CD38, CD154 and CD194 (CCR4) are unused.
  #
  # Output: Fig4F_as_published.pdf / .png / _values.csv / _legend.txt
  # ==============================================================================

  .libPaths("/mnt/data/zz/R4.5_packages")
  suppressMessages({
    library(ggplot2)
    library(dplyr)
    library(ggnewscale)
  })

  HERE <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2/CB_pseudobulk/ADT_analysis"

  FONT    <- "Arial"
  MARKERS <- c("CD71", "CD69", "CD25")       # the three in the published panel
  TP      <- c("2h", "4h", "24h", "72h", "144h")
  DODGE_W <- 0.7

  COND_FILL <- c(Indirect = "#9FB8DA", Direct = "#E8A0A0")

  d <- read.csv(file.path(HERE, "ADT_delta_expression_v4.csv"),
                stringsAsFactors = FALSE) %>%
    filter(Marker_clean %in% MARKERS, !is.na(Delta)) %>%
    mutate(Timepoint = factor(Timepoint, levels = TP),
           Treatment = factor(Treatment, levels = c("Indirect", "Direct")),
           Marker    = factor(Marker_clean, levels = MARKERS),
           Patient   = factor(Patient, levels = names(PAPER_COL)))

  stopifnot(nlevels(droplevels(d$Patient)) == 4, all(MARKERS %in% d$Marker))
  cat("rows:", nrow(d), " patients:", nlevels(droplevels(d$Patient)),
      " markers:", paste(MARKERS, collapse = ", "), "\n")

  p <- ggplot(d, aes(Timepoint, Delta)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55",
               linewidth = 0.3) +
    geom_boxplot(aes(group = interaction(Timepoint, Treatment), fill = Treatment),
                 position = position_dodge(width = DODGE_W), width = 0.55,
                 linewidth = 0.3, colour = "black", alpha = 0.45,
                 outlier.shape = NA, show.legend = FALSE) +
    scale_fill_manual(values = COND_FILL, guide = "none") +
    ggnewscale::new_scale_fill() +
    geom_point(aes(fill = Patient, shape = Treatment,
                   group = interaction(Patient, Treatment)),
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = DODGE_W, seed = 42),
               size = 1.6, colour = "transparent", stroke = 0, alpha = 0.9) +
    scale_fill_manual(values = PAPER_COL, labels = PAPER_LAB, name = "Patient") +
    scale_shape_manual(values = c(Direct = 21, Indirect = 24), name = "Treatment") +
    facet_wrap(~ Marker, ncol = 1, scales = "free_y") +
    labs(x = NULL, y = "\u0394 mean log1p(ADT) vs PBS") +
    guides(
      fill  = guide_legend(order = 2, nrow = 2,
                           override.aes = list(shape = 21, size = 2,
                                               colour = "transparent", stroke = 0)),
      shape = guide_legend(order = 1, nrow = 2,
                           override.aes = list(fill = "grey70", size = 2,
                                               colour = "transparent", stroke = 0))) +
    theme_bw(base_size = 7, base_family = FONT) +
    theme(
      text             = element_text(family = FONT, colour = "black"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", size = 8, colour = "black",
                                      margin = margin(b = 2)),
      panel.border     = element_rect(colour = "black", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
      panel.spacing.y  = unit(3.5, "mm"),
      axis.text        = element_text(colour = "black", size = 6.5),
      axis.title.y     = element_text(face = "bold", size = 7),
      axis.ticks       = element_line(colour = "black", linewidth = 0.3),
      axis.ticks.length = unit(1.5, "pt"),
      legend.position  = "bottom",
      legend.box       = "vertical",
      legend.title     = element_text(face = "bold", size = 6.5),
      legend.text      = element_text(size = 6.5),
      legend.key       = element_blank(),
      legend.key.size  = unit(3.2, "mm"),
      legend.margin    = margin(t = 0, b = 0),
      legend.spacing.y = unit(0.5, "mm"),
      plot.margin      = margin(3, 3, 2, 2))

  cairo_pdf(file.path(HERE, "Fig4F_as_published.pdf"),
            width = 2.9, height = 4.6, family = FONT)
  print(p)
  invisible(dev.off())

  ggsave(file.path(HERE, "Fig4F_as_published.png"), p,
         width = 2.9, height = 4.6, dpi = 300, bg = "white")

  out <- d %>%
    mutate(Patient_paper = PAPER_ID[as.character(Patient)]) %>%
    select(Patient_internal = Patient, Patient_paper, Marker, Treatment,
           Timepoint, Mean_log1p, PBS_Expr, Delta, N_cells) %>%
    arrange(Marker, Treatment, Timepoint, Patient_paper)
  write.csv(out, file.path(HERE, "Fig4F_as_published_values.csv"), row.names = FALSE)

  writeLines(c(
    "Figure 4F. Surface expression of the activation markers CD71, CD69 and CD25",
    "on malignant T cells, shown as the change in mean log1p(ADT) relative to the",
    "matched PBS control of the same patient and timepoint.",
    "",
    "Boxes summarise the four patients within each stimulation; dots are the",
    "individual patients (circles, direct; triangles, indirect). Direct stimulation",
    "is the TRBV-matched superantigen (SEA for CTCL15 and CTCL21, TSST-1 for CTCL9",
    "and CTCL8); indirect stimulation is SEB. n = 4 patients.",
    "",
    "Values plotted: Fig4F_as_published_values.csv. The delta values are taken",
    "unchanged from ADT_delta_expression_v4.csv written by run_adt_v6.R.",
    "The immunomodulatory surface markers measured in the same experiment",
    "(CD70, CD134/OX40, CD223/LAG-3, TIGIT) are shown in Figure 6A."
  ), file.path(HERE, "Fig4F_as_published_legend.txt"))

  cat("written: Fig4F_as_published.pdf/.png/_values.csv/_legend.txt\n")
})
