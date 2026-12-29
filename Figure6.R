#!/usr/bin/env Rscript
# ============================================================================
# Figure 6 — immunomodulatory programme induced by direct
#            superantigen stimulation.
#
# Each panel below runs inside its own local() block, so the panels can be
# run as one script without their variables colliding. Run from this
# directory, or source the file; SCRIPT_DIR resolves the shared files.
# ============================================================================

SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
})
source(file.path(SCRIPT_DIR, "figure_style.R"))


# ----------------------------------------------------------------------------
# 6A  Surface immunomodulatory molecules (ADT)
# ----------------------------------------------------------------------------
local({
  # ==============================================================================
  # Figure 6A — surface expression of immunomodulatory molecules on malignant
  #             T cells (CITE-seq / ADT), direct vs indirect SAg stimulation.
  #
  # Moved out of Figure 4F: Figure 4 keeps the classical activation markers
  # (CD25 (IL2RA), CD69, CD71); Figure 6 shows the immunomodulatory and
  # therapeutically targeted molecules.
  #
  # Value: delta mean log1p(ADT count) against the PBS control of the SAME
  # patient at the SAME timepoint, so each patient is its own reference and the
  # ~3x difference in total ADT depth between conditions cancels. No positivity
  # cutoff is applied: every count contributes.
  #
  # Box = the 4 patients, dots = the individual patients.
  #
  # Not shown:
  #   CD279 (PD-1) - antibody missing from the CTCL21 and CTCL9 staining pools
  #   CD52         - protein essentially unchanged; covered in Figure 6B
  #   KIR3DL2 (CD158k), HLA-DR, CD152 - zero counts in every cell of every
  #                  patient; those antibodies gave no signal at all
  #
  # Output: Fig6A_surface_immunomod.{pdf,png}, source CSV, legend text
  # ==============================================================================

  suppressMessages({
    library(SingleCellExperiment)
    library(ggplot2); library(dplyr); library(tidyr)
    library(ggnewscale); library(patchwork)
  })

  # Locate figure_style.R next to this script, however the script is launched, so
  # the shared palette and the published patient numbering always come from the
  # copy that sits alongside it.

  # where the computed CSVs and panels are written
  OUTDIR <- Sys.getenv("FIG6_OUTDIR", unset = getwd())

  patients   <- c("ZZ_P15", "ZZ_P37", "ZZ_P21", "ZZ_P39")
  direct_sag <- c(ZZ_P15 = "SEA", ZZ_P37 = "SEA", ZZ_P21 = "TSST-1", ZZ_P39 = "TSST-1")
  timepoints <- c("2h", "4h", "24h", "72h", "144h")
  MIN_CELLS  <- 20

  MARKERS <- c(
    "ADT_CD194" = "CD194 (CCR4)",
    "ADT_CD134" = "CD134 (OX40)",
    "ADT_CD223" = "CD223 (LAG-3)",
    "ADT_TIGIT" = "TIGIT",
    "ADT_CD70"  = "CD70",
    "ADT_CD30"  = "CD30 (TNFRSF8)"
  )

  # patient keys here carry the ZZ_ prefix; map onto the shared palette.
  # Paper numbering, see paper_ids.R: internal P37 is paper CTCL21 and internal
  # P21 is paper CTCL9 — the two collide, so do not substitute the number.
  pat_key <- c(ZZ_P15 = "CTCL15", ZZ_P37 = "CTCL21",
               ZZ_P21 = "CTCL9",  ZZ_P39 = "CTCL8")

  TREAT_FILL <- c(Indirect = COND_FILL[["Indirect"]], Direct = COND_FILL[["Direct"]])
  TREAT_LAB  <- c(Indirect = "Indirect (SEB)", Direct = "Direct (SEA / TSST-1)")
  DODGE_W <- 0.74

  # ==============================================================================
  # 1. mean log1p(ADT) per patient x condition x timepoint
  # ==============================================================================
  rows <- list()
  for (pat in patients) {
    cat(" ", pat, "\n")
    base <- file.path("/mnt/data/zz/data/multisce", pat)
    sce  <- readRDS(file.path(base, "sce", "CB_ADT.rds"))
    colData(sce) <- readRDS(file.path(base, "coldata.rds"))

    keep <- as.character(sce$Malignant) == "Malignant" & sce$doublet == FALSE &
      !is.na(sce$Time) & !is.na(sce$Treatment)
    keep[is.na(keep)] <- FALSE
    sce <- sce[, keep]

    sce$Treatment <- as.character(sce$Treatment)
    sce$Treatment[sce$Treatment == "TSST"] <- "TSST-1"
    sce$TreatGroup <- NA_character_
    sce$TreatGroup[sce$Treatment == "PBS"]           <- "PBS"
    sce$TreatGroup[sce$Treatment == direct_sag[pat]] <- "Direct"
    sce$TreatGroup[sce$Treatment == "SEB"]           <- "Indirect"
    sce$Time <- as.character(sce$Time)
    sce <- sce[, !is.na(sce$TreatGroup) & sce$Time %in% timepoints]

    use <- names(MARKERS)[names(MARKERS) %in% rownames(sce)]
    miss <- setdiff(names(MARKERS), rownames(sce))
    if (length(miss)) cat("    missing from the panel:", paste(miss, collapse = ", "), "\n")
    cnt <- counts(sce)[use, , drop = FALSE]

    for (tg in c("PBS", "Direct", "Indirect")) for (tp in timepoints) {
      idx <- sce$TreatGroup == tg & sce$Time == tp
      if (sum(idx) < MIN_CELLS) next
      sub <- cnt[, idx, drop = FALSE]
      for (m in use) rows[[length(rows) + 1]] <- data.frame(
        Patient = pat, Marker = m, Treatment = tg, Timepoint = tp,
        Mean_log1p = mean(log1p(as.numeric(sub[m, ]))), N_cells = sum(idx))
    }
    rm(sce, cnt); gc()
  }
  expr_df <- bind_rows(rows)

  flat <- expr_df %>% group_by(Marker) %>%
    summarise(mx = max(Mean_log1p), .groups = "drop") %>% filter(mx == 0)
  if (nrow(flat))
    cat("\n!! zero signal everywhere for:", paste(flat$Marker, collapse = ", "),
        "- antibody absent from the pool, not biological absence\n")

  # ==============================================================================
  # 2. delta vs the patient's own PBS
  # ==============================================================================
  pbs_df <- expr_df %>% filter(Treatment == "PBS") %>%
    dplyr::select(Patient, Marker, Timepoint, PBS_Expr = Mean_log1p)

  dd <- expr_df %>% filter(Treatment != "PBS") %>%
    left_join(pbs_df, by = c("Patient", "Marker", "Timepoint")) %>%
    mutate(Delta = Mean_log1p - PBS_Expr) %>%
    filter(!is.na(Delta)) %>%
    mutate(Timepoint = factor(Timepoint, levels = timepoints),
           Treatment = factor(Treatment, levels = c("Indirect", "Direct")),
           pat       = factor(pat_key[Patient], levels = names(PAT_FILL)),
           Marker_lab = factor(MARKERS[Marker], levels = unname(MARKERS)))

  write.csv(dd, file.path(OUTDIR, "Fig6A_surface_immunomod.csv"), row.names = FALSE)

  cat("\n=== delta vs PBS, mean over the 4 patients ===\n")
  print(as.data.frame(dd %>% group_by(Marker_lab, Timepoint, Treatment) %>%
    summarise(d = round(mean(Delta), 2), .groups = "drop") %>%
    pivot_wider(names_from = Treatment, values_from = d)), row.names = FALSE)

  cat("\n=== patients with Direct > Indirect (of 4) ===\n")
  print(as.data.frame(dd %>% dplyr::select(pat, Marker_lab, Timepoint, Treatment, Delta) %>%
    pivot_wider(names_from = Treatment, values_from = Delta) %>%
    group_by(Marker_lab, Timepoint) %>%
    summarise(n_dir_gt_ind = sum(Direct > Indirect, na.rm = TRUE),
              n_pairs = sum(!is.na(Direct) & !is.na(Indirect)), .groups = "drop")),
    row.names = FALSE)

  # ==============================================================================
  # 3. plot — same visual system as Figure 6B, different grammar (box vs bar)
  # ==============================================================================
  pd <- position_dodge(width = DODGE_W)

  p <- ggplot(dd, aes(Timepoint, Delta)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +
    geom_boxplot(aes(group = interaction(Timepoint, Treatment), fill = Treatment),
                 position = pd, width = 0.6, linewidth = 0.25,
                 colour = "grey25", alpha = 0.55, outlier.shape = NA) +
    scale_fill_manual(values = TREAT_FILL, labels = TREAT_LAB, name = NULL,
                      guide = guide_legend(order = 1, nrow = 1)) +
    ggnewscale::new_scale_fill() +
    geom_point(aes(fill = pat, group = interaction(pat, Treatment)),
               position = position_jitterdodge(jitter.width = 0.13,
                                               dodge.width = DODGE_W, seed = 42),
               shape = 21, size = 1.25, colour = "grey20", stroke = 0.17, alpha = 0.95) +
    scale_fill_manual(values = PAT_FILL, labels = PAT_LAB, name = NULL,
                      guide = guide_legend(order = 2, nrow = 1,
                                           override.aes = list(size = 2))) +
    facet_wrap(~ Marker_lab, nrow = 1, scales = "free_y") +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 4)) +
    labs(y = expression(Delta ~ "mean log"[1] * "p(ADT) vs PBS")) +
    theme_fig6() +
    theme(strip.text  = element_text(face = "plain"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
          axis.title.y = element_text(size = 8),
          legend.position = "bottom", legend.box = "vertical",
          legend.box.just = "left",
          plot.margin = margin(4, 3, 2, 2))

  cairo_pdf(file.path(OUTDIR, "Fig6A_surface_immunomod.pdf"), width = 7.2, height = 2.5)
  print(p); dev.off()
  png(file.path(OUTDIR, "Fig6A_surface_immunomod.png"), width = 7.2, height = 2.5,
      units = "in", res = 300)
  print(p); dev.off()

  writeLines(c(
    "Figure 6A. Surface immunomodulatory molecules on malignant T cells.",
    "",
    "Change in mean log1p(ADT count) relative to the PBS control of the same",
    "patient at the same timepoint; boxes span the four patients, dots are the",
    "individual patients (red shades, TRBV7-9, direct stimulation by SEA; orange",
    "shades, TRBV20-1, direct stimulation by TSST-1). No positivity cutoff is",
    "applied: every antibody count contributes. Because each patient is",
    "referenced to its own PBS control, the roughly threefold higher total ADT",
    "depth of direct-stimulated cells cancels.",
    paste0("Patient x condition x timepoint groups with fewer than ", MIN_CELLS,
           " malignant"),
    "cells were omitted.",
    "",
    "CD279 (PD-1) is not shown because the antibody was absent from the CTCL21",
    "and CTCL9 staining pools; CD52 is covered in Figure 6B; KIR3DL2 (CD158k),",
    "HLA-DR and CD152 gave zero counts in every cell of every patient and are",
    "therefore uninformative in this panel rather than negative."
  ), file.path(OUTDIR, "Fig6A_surface_immunomod_legend.txt"))

  cat("\n=== DONE ===\n")
})


# ----------------------------------------------------------------------------
# 6B  Immune-checkpoint and mediator genes
# ----------------------------------------------------------------------------
local({
  # ==============================================================================
  # Figure 6B — percentage of malignant T cells expressing immunomodulatory genes
  #             and genes encoding surface molecules targeted by biologics in
  #             CTCL, 72 h after stimulation.
  #
  # 20 genes in three groups of 7 / 7 / 6, one group per row of a 7-column grid.
  #
  # Dropped from the earlier draft because they were at or near zero in every
  # condition, in every patient (reported in the manuscript text instead):
  #   CD274, PDCD1LG2, NT5E, IDO1, LRRC32
  #
  # Bars  = mean of the 4 patients
  # Dots  = the individual patients
  # Value = fraction of malignant cells with >= 1 count for the gene. Percent
  #         positive is used instead of normalised expression because
  #         direct-stimulated malignant cells carry 4-6x more mRNA per cell than
  #         PBS cells, which makes any library-size-normalised value understate
  #         constitutively expressed genes.
  #
  # A bar plot, while the ADT panel is a box plot: the two panels carry different
  # quantities and should not be read as one measurement.
  #
  # Outputs: Fig6B_gene_bars.{pdf,png}, the all-timepoint version, the source
  #          values, and Fig6B_gene_bars_legend.txt (the figure legend text).
  # ==============================================================================

  suppressMessages({
    library(data.table); library(ggplot2); library(ggnewscale); library(patchwork)
  })

  # Locate figure_style.R next to this script, however the script is launched, so
  # the shared palette and the published patient numbering always come from the
  # copy that sits alongside it.

  # where the computed CSVs and panels are written
  OUTDIR <- Sys.getenv("FIG6_OUTDIR", unset = getwd())

  BASE    <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2/CB_pseudobulk"
  DET_RDS <- file.path(BASE, "perpatient_decrate", "allgenes_detrate_perpatient.rds")
  OUT_DIR <- OUTDIR

  MIN_CELLS  <- 20
  MIN_DELTA  <- 10
  timepoints <- c("2h", "4h", "24h", "72h", "144h")
  TP_MAIN    <- "72h"
  NCOL       <- 7

  gene_groups <- list(
    `Immune checkpoints` =
      c("PDCD1", "CTLA4", "TIGIT", "LAG3", "HAVCR2", "ICOS", "BTLA"),
    `Immunosuppressive mediators` =
      c("IL10", "IL10RA", "EBI3", "TGFB1", "ENTPD1", "FOXP3", "IL2RA"),
    `Surface targets of biologics in CTCL` =
      c("TNFRSF8", "CD74", "CD47", "CD52", "KIR3DL2", "CCR4")
  )
  DROPPED <- c("CD274", "PDCD1LG2", "NT5E", "IDO1", "LRRC32")

  GENES   <- unlist(gene_groups, use.names = FALSE)

  direct_sag <- c(P15 = "SEA", P37 = "SEA", P21 = "TSST1", P39 = "TSST1")
  patients   <- c("P15", "P37", "P21", "P39")

  # ==============================================================================
  # 1. detection rate
  # ==============================================================================
  det <- as.data.table(readRDS(DET_RDS))[Gene %in% GENES & Timepoint %in% timepoints]
  det[, `:=`(Treatment = as.character(Treatment),
             Patient   = as.character(Patient),
             Timepoint = as.character(Timepoint))]
  det[Treatment == "TSST", Treatment := "TSST1"]

  det[, Group := NA_character_]
  det[Treatment == "PBS", Group := "PBS"]
  det[Treatment == "SEB", Group := "Indirect"]
  det[mapply(function(p, t) !is.na(direct_sag[p]) && direct_sag[p] == t,
             Patient, Treatment), Group := "Direct"]
  D <- det[!is.na(Group)]
  cat("Dropped", sum(D$n_cells < MIN_CELLS), "rows with <", MIN_CELLS, "cells\n")
  D <- D[n_cells >= MIN_CELLS]

  D[, pct := DetRate * 100]
  # Paper numbering, see paper_ids.R. This used to be sub("^P", "CTCL", Patient),
  # which is wrong after the renumbering: internal P37 is paper CTCL21 and internal
  # P21 is paper CTCL9, so swapping the prefix produced two wrong patient numbers.
  PAT_PAPER <- c(P15 = "CTCL15", P37 = "CTCL21", P21 = "CTCL9", P39 = "CTCL8")
  stopifnot(all(unique(D$Patient) %in% names(PAT_PAPER)))
  D[, pat := factor(PAT_PAPER[Patient], levels = names(PAT_FILL))]
  D[, Group := factor(Group, levels = names(COND_FILL))]
  D[, Timepoint := factor(Timepoint, levels = timepoints)]
  D[, Gene := factor(Gene, levels = GENES)]

  write.csv(D[, .(Gene, pat, Timepoint, Group, n_cells, pct)],
            file.path(OUT_DIR, "Fig6B_gene_bars.csv"), row.names = FALSE)

  # ==============================================================================
  # 2. consistency marks (all 4 patients up vs their own PBS, mean >= MIN_DELTA)
  # ==============================================================================
  wide <- dcast(D, Gene + Timepoint + pat ~ Group, value.var = "pct")
  mk <- wide[, .(n_pat = sum(!is.na(Direct) & !is.na(PBS)),
                 n_up  = sum(Direct > PBS, na.rm = TRUE),
                 mean_delta = mean(Direct - PBS, na.rm = TRUE)),
             by = .(Gene, Timepoint)]
  mk[, sig := n_pat == length(patients) & n_up == length(patients) &
              mean_delta >= MIN_DELTA]
  write.csv(mk, file.path(OUT_DIR, "Fig6B_gene_bars_consistency.csv"), row.names = FALSE)

  cat("\n=== 72 h ===\n")
  s <- merge(dcast(D[Timepoint == TP_MAIN], Gene ~ Group, value.var = "pct",
                   fun.aggregate = mean),
             mk[Timepoint == TP_MAIN, .(Gene, mean_delta, sig)], by = "Gene")
  print(s[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)],
        row.names = FALSE)

  # ==============================================================================
  # 3. plot
  # ==============================================================================
  # headroom for the consistency mark; a percentage cannot exceed 100
  headroom <- function(d, by) {
    t <- d[, .(top = max(pct)), by = by]
    t[, ymax := pmin(100, pmax(top * 1.22, top + 1.5))][]
  }

  build_block <- function(gname, d, bar, mkd, hh, xvar, dodge) {
    genes <- gene_groups[[gname]]
    dd <- d[Gene %in% genes]; bb <- bar[Gene %in% genes]
    hs <- hh[Gene %in% genes]; mm <- mkd[Gene %in% genes]

    pos_pt <- if (dodge)
      position_jitterdodge(jitter.width = 0.14, dodge.width = 0.78, seed = 7) else
      position_jitter(width = 0.13, height = 0, seed = 7)

    p <- ggplot() +
      geom_col(data = bb, aes(.data[[xvar]], pct, fill = Group),
               position = if (dodge) position_dodge(width = 0.78) else "identity",
               width = if (dodge) 0.7 else 0.66, colour = NA) +
      scale_fill_manual(values = COND_FILL, labels = COND_LAB, name = NULL,
                        guide = guide_legend(order = 1, nrow = 1)) +
      ggnewscale::new_scale_fill() +
      geom_point(data = dd, aes(.data[[xvar]], pct, fill = pat,
                                group = if (dodge) Group else NULL),
                 position = pos_pt, shape = 21,
                 size = if (dodge) 1.0 else 1.5,
                 colour = "grey20", stroke = 0.17, alpha = 0.95) +
      scale_fill_manual(values = PAT_FILL, labels = PAT_LAB, name = NULL,
                        guide = guide_legend(order = 2, nrow = 1,
                                             override.aes = list(size = 2))) +
      geom_blank(data = hs, aes(y = ymax)) +
      facet_wrap(~ Gene, ncol = NCOL, scales = "free_y") +
      scale_y_continuous(breaks = breaks_fig6, expand = expansion(mult = c(0, 0.02))) +
      labs(y = NULL, title = gname) +
      # the three bars are identified by colour, so repeating "PBS / Indirect /
      # Direct" under all 20 panels only adds clutter (and collides at this size)
      theme_fig6(x_text = dodge)

    if (nrow(mm)) {
      mm2 <- merge(mm, hs, by = "Gene")
      p <- p + geom_point(
        data = mm2,
        aes(x = if (dodge) .data[[xvar]] else 3, y = ymax * 0.94),
        shape = 17, size = 1.25, colour = "black",
        position = if (dodge) position_nudge(x = 0.26) else position_nudge(x = 0))
    }
    p
  }

  assemble <- function(blocks, ylab) {
    p <- wrap_plots(blocks, ncol = 1, heights = rep(1, length(blocks))) +
      plot_layout(guides = "collect") &
      theme(legend.position = "bottom", legend.box = "vertical",
            legend.box.just = "left")
    wrap_elements(p) +
      labs(tag = ylab) +
      theme(plot.tag = element_text(size = 8, angle = 90, family = FIG_FONT),
            plot.tag.position = "left")
  }

  YLAB <- "Malignant cells expressing (%)"

  # ---- 72 h --------------------------------------------------------------------
  d1   <- D[Timepoint == TP_MAIN]
  bar1 <- d1[, .(pct = mean(pct)), by = .(Gene, Group)]
  h1   <- headroom(d1, "Gene")
  mk1  <- mk[Timepoint == TP_MAIN & sig == TRUE, .(Gene)]

  p1 <- assemble(lapply(names(gene_groups), build_block,
                        d = d1, bar = bar1, mkd = mk1, hh = h1,
                        xvar = "Group", dodge = FALSE), YLAB)

  cairo_pdf(file.path(OUT_DIR, "Fig6B_gene_bars.pdf"), width = 7.2, height = 5.4)
  print(p1); dev.off()
  png(file.path(OUT_DIR, "Fig6B_gene_bars.png"), width = 7.2, height = 5.4,
      units = "in", res = 300)
  print(p1); dev.off()

  # ---- all timepoints ----------------------------------------------------------
  bar2 <- D[, .(pct = mean(pct)), by = .(Gene, Group, Timepoint)]
  h2   <- headroom(D, "Gene")
  mk2  <- mk[sig == TRUE, .(Gene, Timepoint)]

  p2 <- assemble(lapply(names(gene_groups), build_block,
                        d = D, bar = bar2, mkd = mk2, hh = h2,
                        xvar = "Timepoint", dodge = TRUE), YLAB)

  cairo_pdf(file.path(OUT_DIR, "Fig6B_gene_bars_alltime.pdf"), width = 9.6, height = 5.6)
  print(p2); dev.off()
  png(file.path(OUT_DIR, "Fig6B_gene_bars_alltime.png"), width = 9.6, height = 5.6,
      units = "in", res = 300)
  print(p2); dev.off()

  # ==============================================================================
  # 4. figure legend (kept off the figure, as it belongs in the manuscript)
  # ==============================================================================
  writeLines(c(
    "Figure 6B. Immunomodulatory genes and genes encoding surface molecules",
    "targeted by biologics in CTCL, in malignant T cells 72 h after stimulation.",
    "",
    "Bars, percentage of malignant cells with at least one count for the gene,",
    "averaged over the four patients; dots, the individual patients (red shades,",
    "TRBV7-9, direct stimulation by SEA; orange shades, TRBV20-1, direct",
    "stimulation by TSST-1). Patient x condition x timepoint groups with fewer",
    paste0("than ", MIN_CELLS, " malignant cells were omitted. Filled triangles mark genes whose"),
    "detection rate exceeded the patient's own PBS control in all four patients,",
    paste0("by at least ", MIN_DELTA, " percentage points on average (one-sided binomial"),
    "P = 0.0625).",
    "",
    "The percentage of expressing cells is shown rather than normalised",
    "expression because direct-stimulated malignant cells carry 4-6 times more",
    "mRNA per cell than PBS-treated cells, so library-size-normalised values",
    "understate constitutively expressed genes; the detection rate does not",
    "depend on that normalisation.",
    "",
    paste0("Not shown because they were at or near zero in every condition in every ",
           "patient: ", paste(DROPPED, collapse = ", "), ".")
  ), file.path(OUT_DIR, "Fig6B_gene_bars_legend.txt"))

  cat("\n=== DONE ===\n")
})


# ----------------------------------------------------------------------------
# 6A + 6B  combined panel
# ----------------------------------------------------------------------------
local({
  # ==============================================================================
  # Figure 6 A + B, side by side, one PDF (Arial only).  Written from scratch.
  #
  # A (left)  ADT, delta mean log1p(ADT) vs the patient's own PBS, all timepoints.
  #           Style copied from the original ../ADT_analysis/ADT_delta_dodged_v7.pdf
  #           (pale boxes with black outline, circle = Direct, triangle = Indirect,
  #           purple/orange patients, boxed panels, light grid, dashed zero line).
  # B (right) RNA, % of malignant cells expressing, 72 h. Solid grey/blue/red bars.
  #           ONE ggplot on a fixed 4-column grid; every small panel has exactly
  #           the same physical size (ggh4x::force_panelsizes), so all panels line
  #           up in columns. Group titles are inserted as extra rows of the table.
  #
  # Input : Fig6A_surface_immunomod.csv, Fig6B_gene_bars.csv,
  # Output: Fig6AB.pdf / Fig6AB.png
  # ==============================================================================

  suppressMessages({
    library(ggplot2); library(dplyr); library(ggnewscale); library(patchwork)
    library(gtable); library(grid)
  })

  # Reads Fig6A_surface_immunomod.csv and Fig6B_gene_bars.csv, written by
  # fig6A_surface_immunomod_compute.R and fig6B_gene_bars_compute.R.
  HERE <- Sys.getenv("FIG6_OUTDIR", unset = getwd())
  FONT <- "Arial"

  # ---- colours -----------------------------------------------------------------
  # Paper numbering throughout, see paper_ids.R. The compute scripts now write the
  # paper numbers into Fig6A_surface_immunomod.csv and Fig6B_gene_bars.csv, so run those
  # two first; CSVs generated before 2026-12-23 carry the pre-revision labels
  # (CTCL37, CTCL39) and will not match.
  PAT_COL  <- c(CTCL15 = "#4A148C", CTCL21 = "#BA68C8",
                CTCL9  = "#E65100", CTCL8  = "#FFB74D")
  PAT_LAB  <- c(CTCL15 = "CTCL15 (TRBV7-9)", CTCL21 = "CTCL21 (TRBV7-9)",
                CTCL9  = "CTCL9 (TRBV20-1)", CTCL8  = "CTCL8 (TRBV20-1)")
  COND_LAB <- c(PBS = "PBS", Indirect = "Indirect (SEB)",
                Direct = "Direct (SEA / TSST-1)")
  ADT_FILL <- c(Indirect = "#9FB8DA", Direct = "#E8A0A0")         # pale, as original
  ADT_ALPHA <- 0.45
  RNA_FILL <- c(PBS = "#A6A6A6", Indirect = "#2C7BB6", Direct = "#D7191C")  # solid
  SHAPE    <- c(PBS = 22, Indirect = 24, Direct = 21)

  theme_base <- function(base = 7) {
    theme_bw(base_size = base, base_family = FONT) +
      theme(text = element_text(family = FONT, colour = "black"),
            strip.background = element_blank(),
            panel.border     = element_rect(colour = "black", linewidth = 0.4),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
            axis.ticks       = element_line(colour = "black", linewidth = 0.3),
            axis.ticks.length = unit(1.5, "pt"),
            axis.text        = element_text(colour = "black", size = base - 1),
            axis.title       = element_text(face = "bold", size = base),
            legend.position  = "none")
  }

  # ==============================================================================
  # Panel A
  # ==============================================================================
  dA <- read.csv(file.path(HERE, "Fig6A_surface_immunomod.csv")) %>%
    mutate(Timepoint  = factor(Timepoint, levels = c("2h", "4h", "24h", "72h", "144h")),
           Treatment  = factor(Treatment, levels = c("Indirect", "Direct")),
           pat        = factor(pat, levels = names(PAT_COL)),
           Marker_lab = factor(Marker_lab, levels = c(
             "CD134 (OX40)", "CD223 (LAG-3)", "TIGIT", "CD70"))) %>%
    filter(!is.na(Marker_lab))          # CD194 (CCR4) and CD30 (TNFRSF8) dropped

  DODGE <- 0.7
  pA <- ggplot(dA, aes(Timepoint, Delta)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
    geom_boxplot(aes(group = interaction(Timepoint, Treatment), fill = Treatment),
                 position = position_dodge(width = DODGE), width = 0.55,
                 linewidth = 0.3, colour = "black", alpha = ADT_ALPHA,
                 outlier.shape = NA) +
    scale_fill_manual(values = ADT_FILL) +
    new_scale_fill() +
    geom_point(aes(fill = pat, shape = Treatment, group = interaction(pat, Treatment)),
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = DODGE, seed = 42),
               size = 1.2, colour = "transparent", stroke = 0, alpha = 0.9) +
    scale_fill_manual(values = PAT_COL) +
    scale_shape_manual(values = SHAPE) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 4)) +
    facet_wrap(~ Marker_lab, ncol = 2, scales = "free_y") +
    labs(x = "Timepoint", y = "Δ mean log1p(ADT) vs PBS") +
    theme_base() +
    theme(strip.text = element_text(face = "bold", size = 8, margin = margin(b = 2)),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          panel.spacing.x = unit(3, "mm"), panel.spacing.y = unit(2.5, "mm"),
          plot.margin = margin(2, 4, 2, 2))

  # ==============================================================================
  # Panel B data
  # ==============================================================================
  GROUPS <- list(
    "Immune checkpoints"          = c("PDCD1", "CTLA4", "TIGIT", "LAG3",
                                      "HAVCR2", "ICOS", "BTLA"),
    "Immunosuppressive mediators" = c("EBI3", "ENTPD1", "FOXP3")
  )
  NCOL <- 4
  # grid slots, row by row; "" = empty slot so every group starts on a new row
  SLOTS <- unlist(lapply(GROUPS, function(g) {
    c(g, rep("", (NCOL - length(g) %% NCOL) %% NCOL))
  }), use.names = FALSE)
  SLOTS <- SLOTS[seq_len(max(which(SLOTS != "")))]     # drop trailing blanks
  BLANK_ID <- paste0(".blank", seq_len(sum(SLOTS == "")))
  SLOTS[SLOTS == ""] <- BLANK_ID
  GROUP_START_ROW <- {                                   # grid row of each group title
    r <- integer(0); pos <- 1
    for (g in GROUPS) { r <- c(r, (pos - 1) %/% NCOL + 1)
                        pos <- pos + ceiling(length(g) / NCOL) * NCOL }
    setNames(r, names(GROUPS))
  }

  dB <- read.csv(file.path(HERE, "Fig6B_gene_bars.csv")) %>%
    filter(Timepoint == "72h", Gene %in% unlist(GROUPS)) %>%
    mutate(Group = factor(Group, levels = names(RNA_FILL)),
           pat   = factor(pat, levels = names(PAT_COL)),
           Gene  = factor(Gene, levels = SLOTS))
  bars <- dB %>% group_by(Gene, Group) %>% summarise(pct = mean(pct), .groups = "drop")

  # y axis: 0 to a round top, at most 3 equal steps
  STEPS <- c(1, 2, 2.5, 5, 10, 20, 25, 50)
  axis_top <- function(x) {
    need <- max(x * 1.12, 2)
    if (need >= 75) return(100)
    st <- STEPS[which(ceiling(need / STEPS) <= 3)[1]]
    st * ceiling(need / st)
  }
  tops <- dB %>% group_by(Gene) %>% summarise(top = max(pct), .groups = "drop") %>%
    rowwise() %>% mutate(ytop = axis_top(top)) %>% ungroup()
  y_breaks <- function(lim) {
    top <- round(lim[2], 6)
    if (top >= 99.9) return(c(0, 50, 100))
    st <- STEPS[which(abs(top / STEPS - round(top / STEPS)) < 1e-6 &
                      round(top / STEPS) <= 3)[1]]
    seq(0, top, by = st)
  }
  # Panel B is descriptive only: no significance marks
  tops <- mutate(tops, Gene = factor(Gene, levels = SLOTS))
  # one invisible row per blank slot so facet_wrap reserves the position
  blanks <- data.frame(Gene = factor(BLANK_ID, levels = SLOTS), Group = "PBS", pct = 0)

  # ==============================================================================
  # Panel B plot: one facet grid, fixed panel size
  # ==============================================================================
  PANEL_W <- unit(0.58, "in"); PANEL_H <- unit(0.50, "in")

  pB <- ggplot() +
    geom_col(data = bars, aes(Group, pct, fill = Group), width = 0.55, colour = NA) +
    scale_fill_manual(values = RNA_FILL) +
    new_scale_fill() +
    geom_point(data = dB, aes(Group, pct, fill = pat, shape = Group),
               position = position_jitter(width = 0.12, height = 0, seed = 7),
               size = 0.9, colour = "white", stroke = 0.2) +
    scale_fill_manual(values = PAT_COL) +
    scale_shape_manual(values = SHAPE) +
    geom_blank(data = tops, aes(x = "PBS", y = ytop)) +
    geom_blank(data = blanks, aes(x = Group, y = pct)) +
    facet_wrap(~ Gene, ncol = NCOL, scales = "free_y", drop = FALSE) +
    scale_x_discrete(limits = names(RNA_FILL), expand = expansion(add = 0.6)) +
    scale_y_continuous(breaks = y_breaks, limits = c(0, NA),
                       expand = expansion(mult = c(0.08, 0))) +  # lift 0 off the axis so zero points show
    ggh4x::force_panelsizes(rows = PANEL_H, cols = PANEL_W) +
    labs(x = NULL, y = NULL) +
    theme_base() +
    theme(strip.text = element_text(face = "italic", size = 8.5,
                                    margin = margin(t = 1, b = 1.5)),
          strip.clip = "off",
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.spacing.x = unit(1.5, "mm"), panel.spacing.y = unit(1.2, "mm"),
          plot.margin = margin(0, 2, 0, 0))

  gB <- ggplotGrob(pB)

  # remove every grob belonging to a blank slot (panel, strip, axes)
  slot_rc <- function(i) c(row = (i - 1) %/% NCOL + 1, col = (i - 1) %% NCOL + 1)
  for (b in BLANK_ID) {
    rc <- slot_rc(match(b, SLOTS))
    # note ggplot's naming: panel-<col>-<row>, axis-?-<row>-<col>, strip-t-<col>-<row>
    pat_rc <- c(sprintf("^panel-%d-%d$",  rc["col"], rc["row"]),
                sprintf("^axis-[lrtb]-%d-%d$", rc["row"], rc["col"]),
                sprintf("^strip-t-%d-%d$", rc["col"], rc["row"]))
    hit <- grepl(paste(pat_rc, collapse = "|"), gB$layout$name)
    gB$grobs[hit] <- replicate(sum(hit), zeroGrob(), simplify = FALSE)
  }

  # insert a title row above the strip of the first grid row of each group
  panel_l <- min(gB$layout$l[grepl("^panel", gB$layout$name)])
  panel_r <- max(gB$layout$r[grepl("^panel", gB$layout$name)])
  for (g in rev(names(GROUPS))) {
    r <- GROUP_START_ROW[[g]]
    strip_t <- min(gB$layout$t[grepl(sprintf("^strip-t-\\d+-%d$", r), gB$layout$name)])
    gB <- gtable_add_rows(gB, unit(if (r == 1) 11 else 15, "pt"), pos = strip_t - 1)
    gB <- gtable_add_grob(gB, textGrob(g, x = 0, hjust = 0, vjust = 0, y = unit(2, "pt"),
            gp = gpar(fontfamily = FONT, fontface = "bold", fontsize = 7.5)),
            t = strip_t, l = 1, r = panel_r, clip = "off", name = paste0("title-", g))
  }

  # y-axis title on the left
  gB <- gtable_add_cols(gB, unit(15, "pt"), pos = 0)
  panel_rows <- range(gB$layout$t[grepl("^panel", gB$layout$name)])
  gB <- gtable_add_grob(gB, textGrob("Malignant cells expressing (%)", rot = 90, x = unit(4, "pt"),
          gp = gpar(fontfamily = FONT, fontface = "bold", fontsize = 7)),
          t = panel_rows[1], b = panel_rows[2], l = 1, clip = "off")

  # pin B to the top-left of its area (it has a fixed size; do not stretch)
  B_W <- sum(gB$widths); B_H <- sum(gB$heights)
  # (small offset so the "B" tag does not sit on the first group title)
  gB_top <- gtable(widths = unit.c(unit(8, "pt"), B_W, unit(1, "null")),
                   heights = unit.c(unit(10, "pt"), B_H, unit(1, "null")))
  gB_top <- gtable_add_grob(gB_top, gB, t = 2, l = 2)

  # ==============================================================================
  # Legend (shared)
  # ==============================================================================
  lg <- data.frame(Group = factor(names(RNA_FILL), levels = names(RNA_FILL)),
                   pat = factor(names(PAT_COL)[1:3], levels = names(PAT_COL)), y = 1)
  lg <- rbind(lg, data.frame(Group = "Direct", pat = "CTCL8", y = 1))
  pLeg <- ggplot(lg, aes(Group, y)) +
    geom_col(aes(fill = Group), colour = "black", linewidth = 0.25, alpha = ADT_ALPHA) +
    geom_point(aes(shape = Group), fill = "grey40", colour = "transparent", stroke = 0) +
    scale_fill_manual(values = ADT_FILL, labels = COND_LAB, name = "ADT (A)",
                      limits = names(ADT_FILL), na.translate = FALSE,
                      guide = guide_legend(order = 1, nrow = 1)) +
    scale_shape_manual(values = SHAPE, labels = COND_LAB, name = "ADT (A)",
                       limits = names(ADT_FILL), na.translate = FALSE,
                       guide = guide_legend(order = 1, nrow = 1)) +
    new_scale_fill() +
    geom_col(aes(fill = Group), colour = NA) +
    scale_fill_manual(values = RNA_FILL, labels = COND_LAB, name = "RNA (B)",
                      guide = guide_legend(order = 2, nrow = 1)) +
    geom_point(aes(colour = pat), shape = 16) +
    scale_colour_manual(values = PAT_COL, labels = PAT_LAB, name = "Patient",
                        guide = guide_legend(order = 3, nrow = 1,
                                             override.aes = list(size = 2.2))) +
    theme_void(base_family = FONT) +
    theme(legend.position = "bottom", legend.box = "vertical",
          legend.box.just = "left",
          legend.title = element_text(face = "bold", size = 7),
          legend.text = element_text(size = 7),
          legend.key.size = unit(3.4, "mm"), legend.spacing.y = unit(0.5, "mm"),
          legend.margin = margin(0, 0, 0, 0))
  LEG <- cowplot::get_plot_component(pLeg, "guide-box-bottom", return_all = TRUE)
  if (is.list(LEG) && !inherits(LEG, "grob")) LEG <- LEG[[1]]

  # ==============================================================================
  # Assemble
  # ==============================================================================
  fig <- ((wrap_elements(full = pA) + labs(tag = "A")) |
          (wrap_elements(full = gB_top) + labs(tag = "B"))) +
    plot_layout(widths = c(1, 1))
  fig <- wrap_plots(fig, wrap_elements(full = LEG), ncol = 1, heights = c(1, 0.16)) &
    theme(plot.tag = element_text(family = FONT, face = "bold", size = 10))

  W <- 7.2; H <- 3.4
  cairo_pdf(file.path(HERE, "Fig6AB.pdf"), width = W, height = H, family = FONT)
  print(fig); invisible(dev.off())
  png(file.path(HERE, "Fig6AB.png"), width = W, height = H, units = "in", res = 300,
      family = FONT, type = "cairo")
  print(fig); invisible(dev.off())
  cat("B block size (in):", round(convertWidth(B_W, "in", TRUE), 2), "x",
      round(convertHeight(B_H, "in", TRUE), 2), "\nDONE\n")
})


# ----------------------------------------------------------------------------
# 6C  Cytokine and chemokine heatmap
# ----------------------------------------------------------------------------
local({
  # ==============================================================================
  # Cytokine / chemokine heatmap — cutoff-based (no arbitrary top-N)
  #
  # Inclusion rule (Direct vs PBS, pseudobulk DESeq2, apeglm-shrunk LFC):
  #   padj < 0.05  AND  log2FC >= 1 (2-fold)  AND  baseMean >= 20
  #   in at least MIN_TP timepoint(s)
  #   -> same thresholds the DESeq2 script itself uses to count Up/Down genes
  #
  # Input (all from CB_pseudobulk, nothing from the old cytokine_scan CSV):
  #   CB_pseudobulk_matrix.rds        raw pseudobulk counts (all genes)
  #   CB_pseudobulk_metadata.csv      sample -> patient / group / timepoint / n_cells
  #   Direct_vs_PBS/*.csv, Indirect_vs_PBS/*.csv   DESeq2 results per timepoint
  #
  # Heatmap:
  #   value  = per-gene z-score of mean log2(normCount+1) over donors
  #            (size factors estimated ONCE on all 60 PBS/Indirect/Direct samples,
  #             all genes -> one common scale across conditions and timepoints)
  #   blocks = PBS | Indirect (SEB) | Direct (cognate SAg), 2h -> 144h
  #   rows   = split by family (IL / IFN / TNFSF / other / CC / CXC / C,CX3C)
  #   "*"    = that cell passes the same cutoff vs PBS at that timepoint
  #   right  = max Direct log2FC among passing timepoints
  #
  # Outputs (OUT_DIR):
  #   cytokine_heatmap_cutoff.pdf
  #   cytokine_cutoff_audit.csv        every gene in the list + why it is in/out
  #   cytokine_selected_Direct_LFC_padj.csv   per-timepoint LFC/padj of shown genes
  #   cytokine_heatmap_values.csv      z-score matrix as plotted
  # ==============================================================================

  suppressMessages({
    library(ComplexHeatmap)
    library(circlize)
    library(grid)
  })

  # DESeq2 median-ratio size factors, identical to DESeq2::estimateSizeFactorsForMatrix()
  # (written out so the script does not need DESeq2 / its dependencies loaded)
  estimateSizeFactorsForMatrix <- function(counts) {
    lg     <- log(counts)
    lgmean <- rowMeans(lg)                 # log geometric mean per gene
    ok     <- is.finite(lgmean)            # genes with no zero in any sample
    apply(lg[ok, , drop = FALSE], 2, function(x) exp(median(x - lgmean[ok])))
  }

  # ---- paths ----------------------------------------------------------------
  BASE    <- "/mnt/data/zz/projects/20260423pseudobulk_MHCTfig3_v2/CB_pseudobulk"
  OUT_DIR <- file.path(BASE, "cytokine_scan", "heatmap_cutoff")
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

  # ---- cutoffs (the whole point: explicit and reportable) -------------------
  PADJ_CUT     <- 0.05
  LFC_CUT      <- 1      # log2 -> 2-fold
  BASEMEAN_CUT <- 20     # same as n_up/n_down in the DESeq2 script
  MIN_TP       <- 1      # pass in >= this many timepoints (2 = stricter, but loses transient early genes)
  DIRECTION    <- "up"   # "up" = Direct-induced only; "both" = |log2FC|

  timepoints <- c("2h", "4h", "24h", "72h", "144h")
  conditions <- c("PBS", "Indirect", "Direct")
  cond_label <- c(PBS = "PBS", Indirect = "Indirect (SEB)", Direct = "Direct (SEA / TSST-1)")

  # ---- gene families ----------------------------------------------------------
  gene_families <- list(
    `Interleukins` = c("IL1A","IL1B","IL1RN","IL2","IL3","IL4","IL5","IL6","IL7","IL9",
                       "IL10","IL11","IL12A","IL12B","IL13","IL15","IL16","IL17A","IL17B","IL17C",
                       "IL17D","IL17F","IL18","IL19","IL20","IL21","IL22","IL23A","IL24","IL25","IL26",
                       "IL27","EBI3","IL31","IL32","IL33","IL34","IL36A","IL36B","IL36G","IL36RN",
                       "IL37","IL38"),
    `Interferons` = c("IFNA1","IFNA2","IFNA4","IFNA5","IFNA6","IFNA7","IFNA8","IFNA10",
                      "IFNA13","IFNA14","IFNA16","IFNA17","IFNA21","IFNB1","IFNG","IFNK","IFNL1",
                      "IFNL2","IFNL3","IFNL4","IFNW1"),
    `TNF superfamily` = c("TNF","LTA","LTB","FASLG","CD40LG","CD70","TNFSF4","TNFSF8",
                          "TNFSF9","TNFSF10","TNFSF11","TNFSF12","TNFSF13","TNFSF13B","TNFSF14",
                          "TNFSF15","TNFSF18"),
    `TGF / CSF / other` = c("TGFB1","TGFB2","TGFB3","TGFA","CSF1","CSF2","CSF3","KITLG",
                            "FLT3LG","EPO","THPO","MIF","LIF","OSM"),
    `CC chemokines` = c("CCL1","CCL2","CCL3","CCL3L1","CCL3L3","CCL4","CCL4L1","CCL4L2",
                        "CCL5","CCL7","CCL8","CCL11","CCL13","CCL14","CCL15","CCL16","CCL17","CCL18",
                        "CCL19","CCL20","CCL21","CCL22","CCL23","CCL24","CCL25","CCL26","CCL27","CCL28"),
    `CXC chemokines` = c("CXCL1","CXCL2","CXCL3","PF4","CXCL5","CXCL6","PPBP","CXCL8",
                         "CXCL9","CXCL10","CXCL11","CXCL12","CXCL13","CXCL14","CXCL16","CXCL17"),
    `C / CX3C chemokines` = c("XCL1","XCL2","CX3CL1")
  )
  fam_df <- data.frame(gene   = unlist(gene_families, use.names = FALSE),
                       family = rep(names(gene_families), lengths(gene_families)),
                       stringsAsFactors = FALSE)
  fam_df <- fam_df[!duplicated(fam_df$gene), ]

  # ==============================================================================
  # 1. DESeq2 results -> pass / fail per gene x comparison x timepoint
  # ==============================================================================
  read_deg <- function(comp, tp) {
    f <- file.path(BASE, paste0(comp, "_vs_PBS"), paste0(comp, "_vs_PBS_", tp, ".csv"))
    if (!file.exists(f)) { warning("missing: ", f); return(NULL) }
    d <- read.csv(f, stringsAsFactors = FALSE)
    d <- d[d$gene %in% fam_df$gene, c("gene", "baseMean", "log2FoldChange", "padj")]
    if (nrow(d) == 0) return(NULL)
    d$comparison <- comp
    d$timepoint  <- tp
    d
  }
  deg <- do.call(rbind, unlist(lapply(c("Direct", "Indirect"), function(cmp)
    lapply(timepoints, function(tp) read_deg(cmp, tp))), recursive = FALSE))

  lfc_ok <- if (DIRECTION == "up") deg$log2FoldChange >= LFC_CUT else abs(deg$log2FoldChange) >= LFC_CUT
  deg$bm_ok   <- !is.na(deg$baseMean) & deg$baseMean >= BASEMEAN_CUT
  deg$padj_ok <- !is.na(deg$padj) & deg$padj < PADJ_CUT
  deg$lfc_ok  <- !is.na(lfc_ok) & lfc_ok
  deg$pass    <- deg$bm_ok & deg$padj_ok & deg$lfc_ok

  # ---- audit: why each gene is in or out (Direct vs PBS) ----------------------
  dir_deg <- deg[deg$comparison == "Direct", ]
  audit <- do.call(rbind, lapply(fam_df$gene, function(g) {
    d <- dir_deg[dir_deg$gene == g, ]
    if (nrow(d) == 0)
      return(data.frame(gene = g, n_tp_tested = 0, max_baseMean = NA, min_padj = NA,
                        max_log2FC = NA, n_tp_pass = 0,
                        status = "not tested (too few counts, filtered before DESeq2)"))
    n_pass <- sum(d$pass)
    status <- if (n_pass >= MIN_TP)                   "SHOWN"
    else if (n_pass > 0)                    sprintf("passes in %d tp (< MIN_TP)", n_pass)
    else if (!any(d$bm_ok))                 "fail: baseMean"
    else if (!any(d$bm_ok & d$padj_ok))     "fail: padj"
    else                                    "fail: log2FC (significant but < cutoff)"
    data.frame(gene = g, n_tp_tested = nrow(d),
               max_baseMean = round(max(d$baseMean, na.rm = TRUE), 1),
               min_padj     = signif(min(d$padj, na.rm = TRUE), 3),
               max_log2FC   = round(max(d$log2FoldChange, na.rm = TRUE), 2),
               n_tp_pass    = n_pass, status = status)
  }))
  audit$family <- fam_df$family[match(audit$gene, fam_df$gene)]
  write.csv(audit, file.path(OUT_DIR, "cytokine_cutoff_audit.csv"), row.names = FALSE)

  cat("=== Cutoff audit (", nrow(audit), " genes in list) ===\n", sep = "")
  print(table(sub(" \\(.*", "", audit$status)))

  sel <- audit$gene[audit$status == "SHOWN"]
  cat("\nShown:", length(sel), "genes\n ", paste(sel, collapse = ", "), "\n\n")
  if (length(sel) < 2) stop("Fewer than 2 genes pass the cutoff — nothing sensible to cluster.")

  # per-timepoint LFC / padj table for the shown genes
  wide <- reshape(dir_deg[dir_deg$gene %in% sel, c("gene", "timepoint", "log2FoldChange", "padj")],
                  idvar = "gene", timevar = "timepoint", direction = "wide")
  wide$family <- fam_df$family[match(wide$gene, fam_df$gene)]
  write.csv(wide, file.path(OUT_DIR, "cytokine_selected_Direct_LFC_padj.csv"), row.names = FALSE)

  # ==============================================================================
  # 2. Normalized counts from the CB pseudobulk raw matrix (one common scale)
  # ==============================================================================
  mat   <- readRDS(file.path(BASE, "CB_pseudobulk_matrix.rds"))
  smeta <- read.csv(file.path(BASE, "CB_pseudobulk_metadata.csv"),
                    row.names = 1, stringsAsFactors = FALSE)

  keep_s <- rownames(smeta)[smeta$group %in% conditions & smeta$n_cells > 0]
  cm <- as.matrix(mat[, keep_s]); storage.mode(cm) <- "integer"
  cat("Samples for size factors:", ncol(cm), "(Exclude + zero-cell samples dropped)\n")

  sf     <- estimateSizeFactorsForMatrix(cm)
  normc  <- sweep(cm[sel, , drop = FALSE], 2, sf, "/")
  colnames(normc) <- with(smeta[keep_s, ], paste(group, timepoint, patient, sep = "_"))

  # mean over donors of log2(norm + 1)
  logn <- log2(normc + 1)
  grp  <- sub("_[^_]+$", "", colnames(logn))          # Direct_24h_P15 -> Direct_24h
  col_order <- as.vector(outer(timepoints, conditions, function(t, c) paste(c, t, sep = "_")))
  col_order <- col_order[col_order %in% grp]
  agg <- do.call(cbind, lapply(col_order, function(g) rowMeans(logn[, grp == g, drop = FALSE])))
  colnames(agg) <- col_order
  rownames(agg) <- sel

  z <- t(scale(t(agg)))
  z[is.na(z)] <- 0
  write.csv(z, file.path(OUT_DIR, "cytokine_heatmap_values.csv"))

  # ==============================================================================
  # 3. Significance marks + annotations
  # ==============================================================================
  sig <- matrix(FALSE, nrow(z), ncol(z), dimnames = dimnames(z))
  pd  <- deg[deg$pass & deg$gene %in% sel, ]
  for (k in seq_len(nrow(pd))) {
    cn <- paste(pd$comparison[k], pd$timepoint[k], sep = "_")
    if (cn %in% colnames(sig)) sig[pd$gene[k], cn] <- TRUE
  }

  max_lfc <- tapply(dir_deg$log2FoldChange[dir_deg$pass], dir_deg$gene[dir_deg$pass], max)[sel]

  right_anno <- rowAnnotation(
    `max log2FC\n(Direct vs PBS)` = anno_barplot(
      as.numeric(max_lfc), width = unit(1.6, "cm"), border = FALSE,
      gp = gpar(fill = "grey35", col = NA),
      axis_param = list(gp = gpar(fontsize = 7))),
    annotation_name_gp = gpar(fontsize = 8), annotation_name_rot = 0
  )

  col_cond <- factor(sub("_.*$", "", colnames(z)), levels = conditions, labels = cond_label[conditions])
  col_tp   <- sub("^[^_]+_", "", colnames(z))

  col_fun <- colorRamp2(c(-2, -1, 0, 1, 2),
                        c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"))

  # ==============================================================================
  # 4. Heatmap
  # ==============================================================================
  ht <- Heatmap(
    z,
    name                 = "Z-score",
    col                  = col_fun,
    cluster_rows         = TRUE,
    clustering_distance_rows = "euclidean",
    clustering_method_rows   = "average",
    row_dend_side        = "left",
    right_annotation     = right_anno,
    row_dend_width       = unit(1.2, "cm"),
    row_names_side       = "left",
    row_names_gp         = gpar(fontsize = 9, fontface = "italic"),
    cluster_columns      = FALSE,
    column_split         = col_cond,
    column_gap           = unit(2.5, "mm"),
    column_title_gp      = gpar(fontsize = 10, fontface = "bold"),
    column_labels        = col_tp,
    column_names_rot     = 0,
    column_names_centered = TRUE,
    column_names_gp      = gpar(fontsize = 8),
    border               = TRUE,
    border_gp            = gpar(col = "black", lwd = 0.6),
    rect_gp              = gpar(col = "white", lwd = 0.5),
    cell_fun = function(j, i, x, y, w, h, fill) {
      if (sig[i, j]) grid.text("*", x, y - unit(0.6, "mm"), gp = gpar(fontsize = 10, fontface = "bold"))
    },
    heatmap_legend_param = list(title = "Z-score", at = -2:2,
                                title_gp = gpar(fontsize = 9, fontface = "bold"),
                                labels_gp = gpar(fontsize = 8),
                                legend_height = unit(3, "cm"))
  )

  title_txt <- sprintf(
    "Superantigen-induced cytokines & chemokines (n = %d)\nDirect vs PBS: padj < %g, log2FC %s %g, baseMean >= %g in >= %d timepoint",
    length(sel), PADJ_CUT, if (DIRECTION == "up") ">=" else "|>=|", LFC_CUT, BASEMEAN_CUT, MIN_TP)
  foot_txt <- "* padj < 0.05, log2FC >= 1, baseMean >= 20 vs PBS at that timepoint (DESeq2 Wald test, BH-adjusted; ~ patient + group). Values: z-score of mean log2(normalized count + 1), 4 donors."

  pdf_w <- 9
  pdf_h <- max(4, length(sel) * 0.2 + 2)
  pdf_file <- file.path(OUT_DIR, "cytokine_heatmap_cutoff.pdf")
  pdf(pdf_file, width = pdf_w, height = pdf_h)
  draw(ht,
       column_title    = title_txt,
       column_title_gp = gpar(fontsize = 11, fontface = "bold"),
       heatmap_legend_side = "right")
  grid.text(foot_txt, x = unit(0.02, "npc"), y = unit(4, "mm"), just = "left",
            gp = gpar(fontsize = 7, col = "grey30"))
  dev.off()

  cat("\n=== DONE ===\n", pdf_file, "\n",
      sprintf("%.1f x %.1f in, %d genes x %d cols\n", pdf_w, pdf_h, nrow(z), ncol(z)), sep = "")
})


# ----------------------------------------------------------------------------
# 6D  IL-10 secretion (MSD)
# ----------------------------------------------------------------------------
local({
  ## Figure 6B (Meso Scale Discovery, MSD)
  ## IL-10 @ 72h : bar = mean ± SEM of 4 patients, dots = individual patients
  ## broken y-axis (500 - 1450 squished), no extra packages needed
  ## in:  data/mesoscale/ (MSD export + sample sheet, see data/README.md)
  ## out: results/qPCR_FACS

  library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(scales)

  OUT <- "results/qPCR_FACS"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

  msd <- read.delim("data/mesoscale/20251124_NOE_2025_prøvehold3_MSD.tsv",
                    check.names=FALSE)
  smp <- read_xlsx("data/mesoscale/20251110 Mesoscale sample sheet.xlsx")

  tg <- c(P15="SEA", P37="SEA", P21="TSST", P39="TSST")

  d <- msd |>
    dplyr::rename(Barcode = Source_Tube_ID) |>
    dplyr::inner_join(smp[, c("Barcode","Sample")], by="Barcode") |>
    dplyr::filter(!Barcode %in% paste0("NOE_", 1221:1234),
                  grepl("^IL-?\\s*10$", assay, ignore.case=TRUE)) |>
    tidyr::separate(Sample, c("Patient","Time","Trt"), sep="_") |>
    dplyr::mutate(Trt  = sub("^r", "", Trt),              # strip leading r FIRST
                  Trt  = sub("^TSST-?1$", "TSST", Trt),   # then normalise TSST1 -> TSST
                  conc = calc_conc_imputed * 2) |>
    dplyr::filter(Patient %in% names(tg), Time == "72h",
                  Trt == "PBS" | Trt == "SEB" | Trt == tg[Patient]) |>
    dplyr::mutate(Group = factor(ifelse(Trt=="PBS", "PBS",
                                        ifelse(Trt=="SEB", "Indirect (SEB)", "Direct (SAg)")),
                                 levels=c("PBS","Indirect (SEB)","Direct (SAg)")),
                  Patient = factor(Patient, levels=c("P15","P37","P21","P39"))) |>
    dplyr::group_by(Patient, Group) |>
    dplyr::summarise(conc = mean(conc), .groups="drop")

  m <- d |> dplyr::group_by(Group) |>
    dplyr::summarise(mean = mean(conc), se = sd(conc)/sqrt(dplyr::n()))

  ## sanity check: should be 12 rows (4 patients x 3 groups)
  print(as.data.frame(d)); print(as.data.frame(m))
  cat("rows =", nrow(d), " max =", round(max(d$conc),1), "pg/mL\n")

  ## ---- squish 500-1450 into a thin band ----
  LO <- 500; HI <- 1450; SQ <- 0.06
  sq_t <- trans_new("sq",
                    transform = function(x) ifelse(x <= LO, x,
                                                   ifelse(x >= HI, LO + (HI-LO)*SQ + (x-HI),
                                                          LO + (x-LO)*SQ)),
                    inverse   = function(y) ifelse(y <= LO, y,
                                                   ifelse(y >= LO + (HI-LO)*SQ, HI + (y - LO - (HI-LO)*SQ),
                                                          LO + (y-LO)/SQ)))

  p <- ggplot(m, aes(Group, mean, fill=Group)) +
    geom_col(width=.65, colour="black") +
    geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=.15) +
    geom_point(data=d, aes(Group, conc, shape=Patient), inherit.aes=FALSE,
               position=position_jitter(width=.12, height=0),
               size=3, fill="white") +
    annotate("text", x=0.35, y=(LO+HI)/2, label="//", size=5) +
    coord_cartesian(clip="off") +
    # Keep the internal P-numbers as the data key, but publish the paper numbers:
    # internal P37 is CTCL21 and internal P21 is CTCL9, so the legend would
    # otherwise name the wrong patients. See paper_ids.R.
    scale_shape_manual(values=c(21,22,23,24),
                       labels=c(P15="CTCL15", P37="CTCL21",
                                P21="CTCL9",  P39="CTCL8")) +
    scale_fill_manual(values=c("grey70","#74ADD1","#D62728")) +
    scale_y_continuous(trans=sq_t, breaks=c(0,100,200,300,400,500,1500,1600),
                       expand=expansion(mult=c(0,.03))) +
    labs(title="IL-10 at 72h", x=NULL, y="IL-10 (pg/mL)", fill=NULL) +
    theme_classic(14) + theme(plot.title=element_text(hjust=.5, face="bold"))

  ggsave(file.path(OUT,"IL10_72h.pdf"), p, width=6, height=6)
  write.csv(d, file.path(OUT,"IL10_72h_per_patient.csv"), row.names=FALSE)
  cat("done ->", OUT, "\n")
})
