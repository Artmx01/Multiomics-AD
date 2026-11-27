# Shared style for every figure of the paper (adapted from AD_TF_msex).
#
# Change fonts, sizes, colors, orders or figure sizes HERE and all plots of the
# workflow follow. Plot scripts load it with:
#   source(snakemake@input[["theme"]])
# (the theme is an input of each plot rule, so editing it re-makes the plots)

library(ggplot2)


# ---- Fonts and sizes --------------------------------------------------------

PUB_FONT <- "sans" # e.g. "Helvetica" or "Arial" if the journal asks for it
PUB_BASE_SIZE <- 7 # pt; most journals want 5-8 pt at final print size
PUB_TITLE_SIZE <- 8 # pt; panel titles
PUB_TAG_SIZE <- 9 # pt; panel letters (a, b, c...)
PUB_LINE_WIDTH <- 0.3 # mm; axis lines and ticks
PUB_LABEL_SIZE <- (PUB_BASE_SIZE - 1) / .pt # geom_text() size (in mm)

INK <- "black"
INK_SECONDARY <- "grey30"
COL_NEUTRAL <- "grey60"


# ---- Figure sizes (mm, Nature column widths) --------------------------------

FIG_WIDTH <- c(single = 89, onehalf = 120, double = 183)
FIG_MAX_HEIGHT <- 247
FIG_DPI <- 600


# ---- Colors: Nature Publishing Group palette (same hex as ggsci::pal_npg) ---

NPG <- c(
  red = "#E64B35", cyan = "#4DBBD5", green = "#00A087", blue = "#3C5488",
  salmon = "#F39B7F", lavender = "#8491B4", mint = "#91D1C2",
  darkred = "#DC0000", brown = "#7E6148", tan = "#B09C85"
)


# ---- Conditions -------------------------------------------------------------

CONDITION_ORDER <- c("control", "AD")
CONDITION_LABELS <- c(control = "Control", AD = "AD")
COL_CONDITION <- c(control = NPG[["blue"]], AD = NPG[["red"]])


# ---- Layers (omics) -----------------------------------------------------------

LAYER_ORDER <- c("methyl", "rnaseq", "mirna")
# The layer of the genes is called "RNA" in every figure
LAYER_LABELS <- c(methyl = "CpG sites", rnaseq = "RNA", mirna = "miRNAs")
# Short name of one node of each layer, for edge types ("CpG–RNA")
LAYER_NODE <- c(methyl = "CpG", rnaseq = "RNA", mirna = "miRNA")
# Okabe-Ito colors (color-blind safe), different from the blue/red of the
# conditions so that no color means two things
COL_LAYER <- c(methyl = "#009E73", rnaseq = "#E69F00", mirna = "#CC79A7")


# ---- Features in one condition or in both -------------------------------------

SHARING_ORDER <- c("control", "both", "AD")
SHARING_LABELS <- c(control = "Control only", both = "Both", AD = "AD only")
COL_SHARING <- c(control = COL_CONDITION[["control"]], both = COL_NEUTRAL, AD = COL_CONDITION[["AD"]])


# ---- Helpers ------------------------------------------------------------------

# Long names (pathways...) cut to n characters, with an ellipsis
shorten <- function(x, n) {
  ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
}

# 4447 -> "4,447"
format_n <- function(x) format(x, big.mark = ",", trim = TRUE)

# Save one figure as PDF (vector) and JPEG (FIG_DPI); width and height in mm
save_figure <- function(plot, pdf, jpeg, width, height) {
  ggsave(pdf, plot, width = width, height = height, units = "mm", device = cairo_pdf)
  ggsave(jpeg, plot, width = width, height = height, units = "mm", dpi = FIG_DPI)
}


# ---- Theme --------------------------------------------------------------------

theme_pub <- function(base_size = PUB_BASE_SIZE, base_family = PUB_FONT) {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      text = element_text(colour = INK),
      axis.text = element_text(size = base_size, colour = INK_SECONDARY),
      axis.title = element_text(size = base_size),
      axis.line = element_line(linewidth = PUB_LINE_WIDTH),
      axis.ticks = element_line(linewidth = PUB_LINE_WIDTH),
      plot.title = element_text(size = PUB_TITLE_SIZE, face = "bold"),
      plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size, face = "bold"),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      legend.key.size = unit(3, "mm"),
      legend.position = "top",
      legend.justification = "left",
      panel.spacing = unit(2, "mm"),
      plot.margin = margin(2, 2, 2, 2, "mm")
    )
}


# ---- Scales -------------------------------------------------------------------

scale_fill_condition <- function(...) {
  scale_fill_manual(values = COL_CONDITION, labels = CONDITION_LABELS, name = "Condition", ...)
}
scale_fill_sharing <- function(...) {
  scale_fill_manual(values = COL_SHARING, labels = SHARING_LABELS, name = "Selected in",
                    drop = FALSE, ...)
}
