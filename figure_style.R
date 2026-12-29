# ==============================================================================
# Shared visual style for the Figure 6 panels.
#
# Conventions follow the usual conventions of a primary research figure rather
# than the ggplot defaults: no panel borders, no shaded strip backgrounds, no
# gridlines, axis lines only where an axis is read, left-aligned italic panel
# titles, few tick marks, and no explanatory text burned into the figure (that
# belongs in the legend, written to a .txt beside each panel).
# ==============================================================================

suppressMessages({ library(ggplot2) })

FIG_FONT <- "sans"

# Condition fills: neutral grey for the control, blue for indirect, red for
# direct, matching the rest of the manuscript.
COND_FILL <- c(PBS      = "#C9C9C9",
               Indirect = "#6BAED6",
               Direct   = "#CB181D")
COND_LAB  <- c(PBS      = "PBS",
               Indirect = "Indirect (SEB)",
               Direct   = "Direct (SEA / TSST-1)")

# Patients: red shades = TRBV7-9 (direct = SEA), orange = TRBV20-1 (TSST-1).
# Paper numbering (see paper_ids.R). Each colour stays with the same patient as
# before the renumbering: CTCL37 -> CTCL21, CTCL21 -> CTCL9, CTCL39 -> CTCL8.
PAT_FILL <- c(CTCL15 = "#F4A7AA", CTCL21 = "#D1262C",
              CTCL9  = "#FBD08E", CTCL8  = "#E8912A")
PAT_LAB  <- c(CTCL15 = "CTCL15 (TRBV7-9)", CTCL21 = "CTCL21 (TRBV7-9)",
              CTCL9  = "CTCL9 (TRBV20-1)", CTCL8  = "CTCL8 (TRBV20-1)")

# Superantigens. Control grey, SEA red and SEB blue are sampled from the
# published Figure 5D, which defines the treatment palette; TSST-1 takes the
# orange of the TRBV20-1 (TSST-1-stimulated) patients in the published
# Figure 6A. Blue stays reserved for SEB, so no colour stands for two
# superantigens.
SAG_FILL <- c(Control  = "#A8A9AC",
              SEA      = "#ED1C24",
              SEB      = "#386FAD",
              `TSST-1` = "#F6A145")
SAG_LAB  <- c(Control = "Control", SEA = "SEA", SEB = "SEB", `TSST-1` = "TSST-1")

theme_fig6 <- function(base_size = 7.5, x_text = TRUE) {
  th <- theme_void(base_size = base_size, base_family = FIG_FONT) +
    theme(
      # panel titles: left-aligned italic gene / marker name, no box, no fill
      strip.background = element_blank(),
      strip.text       = element_text(size = base_size + 0.5, hjust = 0,
                                      face = "italic", colour = "black",
                                      margin = margin(b = 1.5)),
      strip.clip       = "off",

      panel.background = element_blank(),
      panel.border     = element_blank(),
      panel.grid       = element_blank(),
      panel.spacing.x  = unit(3.2, "mm"),
      panel.spacing.y  = unit(4.5, "mm"),

      axis.line.y      = element_line(colour = "black", linewidth = 0.3),
      axis.line.x      = element_line(colour = "black", linewidth = 0.3),
      axis.ticks.y     = element_line(colour = "black", linewidth = 0.3),
      axis.ticks.x     = element_blank(),
      axis.ticks.length = unit(1.1, "pt"),
      axis.text.y      = element_text(size = base_size - 0.5, colour = "black",
                                      margin = margin(r = 1)),
      axis.title.y     = element_text(size = base_size + 0.5, angle = 90,
                                      colour = "black", margin = margin(r = 2)),
      axis.title.x     = element_blank(),

      legend.position  = "bottom",
      legend.title     = element_text(size = base_size, colour = "black"),
      legend.text      = element_text(size = base_size, colour = "black"),
      legend.key       = element_blank(),
      legend.key.size  = unit(3.2, "mm"),
      legend.margin    = margin(t = 1, b = 0),
      legend.box.spacing = unit(1.5, "mm"),
      legend.spacing.x = unit(2, "mm"),

      plot.title       = element_text(size = base_size + 0.5, face = "bold",
                                      hjust = 0, margin = margin(b = 3)),
      plot.margin      = margin(9, 3, 2, 2)
    )
  if (x_text) {
    th <- th + theme(axis.text.x = element_text(size = base_size - 0.5,
                                                colour = "black",
                                                margin = margin(t = 1)))
  } else {
    th <- th + theme(axis.text.x = element_blank())
  }
  th
}

# Three ticks at most, always including zero, never above the data.
breaks_fig6 <- function(limits) {
  hi <- limits[2]
  if (!is.finite(hi) || hi <= 0) return(c(0, 1))
  step <- 10^floor(log10(hi))
  for (m in c(1, 2, 2.5, 5, 10)) if (hi / (step * m) <= 2.2) { step <- step * m; break }
  b <- seq(0, hi, by = step)
  if (length(b) > 4) b <- b[seq(1, length(b), length.out = 3)]
  b
}
