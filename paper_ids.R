# ==============================================================================
# Patient identifiers — single source of truth.
# Source: MHC-T_binding_patient_list_renumbered_v2.xlsx (2026-12-23).
#
# The paper was renumbered during revision. The internal P-number and the paper
# CTCL-number COLLIDE without matching, which is the one thing to get right:
#
#     internal P21  ->  paper CTCL9     (TRBV20-1)
#     internal P37  ->  paper CTCL21    (TRBV7-9)
#
# so a figure that prints "CTCL21" from an internal P21 is showing the wrong
# patient's number. Older scripts in this tree hardcode the pre-revision labels
# CTCL15 / CTCL37 / CTCL21 / CTCL39; those four strings are internal identities,
# not paper numbers. Use PAPER_ID / PAPER_LAB below instead.
# ==============================================================================

# internal SCE directory name -> paper ID
PAPER_ID <- c(ZZ_P15 = "CTCL15",
              ZZ_P37 = "CTCL21",
              ZZ_P21 = "CTCL9",
              ZZ_P39 = "CTCL8")

# short internal name -> paper ID
PAPER_ID_SHORT <- c(P15 = "CTCL15", P37 = "CTCL21",
                    P21 = "CTCL9",  P39 = "CTCL8")

# pre-revision figure label -> paper ID (for scripts that already emit the old one)
PAPER_ID_LEGACY <- c(CTCL15 = "CTCL15", CTCL37 = "CTCL21",
                     CTCL21 = "CTCL9",  CTCL39 = "CTCL8")

# Full pre-revision -> published mapping for all 22 patients. Raw data files
# (Excel sheets, FACS exports) still carry the pre-revision names, so read them
# unchanged and remap on the way in:
#     patients <- OLD_TO_NEW[patients]
# Never substitute the number itself: CTCL21 and CTCL37 swap places, and the
# pre-revision names run up to CTCL39 while the published ones stop at CTCL22.
OLD_TO_NEW <- c(
  CTCL32 = "CTCL1",  CTCL38 = "CTCL2",  CTCL14 = "CTCL3",  CTCL3  = "CTCL4",
  CTCL10 = "CTCL5",  CTCL16 = "CTCL6",  CTCL19 = "CTCL7",  CTCL39 = "CTCL8",
  CTCL21 = "CTCL9",  CTCL26 = "CTCL10", CTCL22 = "CTCL11", CTCL35 = "CTCL12",
  CTCL23 = "CTCL13", CTCL2  = "CTCL14", CTCL15 = "CTCL15", CTCL33 = "CTCL16",
  CTCL13 = "CTCL17", CTCL18 = "CTCL18", CTCL17 = "CTCL19", CTCL7  = "CTCL20",
  CTCL37 = "CTCL21", CTCL6  = "CTCL22")

# the eight patients whose malignant cells bound a SAg-MHCII tetramer, published IDs
HIGH_BINDERS <- c("CTCL1", "CTCL6", "CTCL8", "CTCL9",
                  "CTCL14", "CTCL15", "CTCL16", "CTCL21")

# matched superantigen
DIRECT_SAG <- c(ZZ_P15 = "SEA", ZZ_P37 = "SEA",
                ZZ_P21 = "TSST-1", ZZ_P39 = "TSST-1")

TRBV <- c(ZZ_P15 = "TRBV7-9", ZZ_P37 = "TRBV7-9",
          ZZ_P21 = "TRBV20-1", ZZ_P39 = "TRBV20-1")

# ready-made figure labels, in the order used throughout the paper
PAPER_LAB <- c(ZZ_P15 = "CTCL15 (TRBV7-9)",
               ZZ_P37 = "CTCL21 (TRBV7-9)",
               ZZ_P21 = "CTCL9 (TRBV20-1)",
               ZZ_P39 = "CTCL8 (TRBV20-1)")

# Colours: purple shades = TRBV7-9 (direct = SEA), orange = TRBV20-1 (TSST-1).
# Same four colours as the submitted Figures 4 and 6; keep them for every panel.
PAPER_COL <- c(ZZ_P15 = "#4A148C", ZZ_P37 = "#BA68C8",
               ZZ_P21 = "#E65100", ZZ_P39 = "#FFB74D")
