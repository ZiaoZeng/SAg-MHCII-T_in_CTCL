#!/usr/bin/env Rscript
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
source("scripts/00_config.R")
BASE    <- PB_DIR
OUT_DIR <- file.path(FIG_DIR, "cytokine_heatmap")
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