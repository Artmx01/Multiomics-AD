# plot_figure1.R
# Figure 1. Architecture of the multilayer networks of control and AD.
#   a  Features of each layer selected by SGCCA only in control, in both, or
#      only in AD
#   b  The multilayer network of each condition (network_drawing.R): color =
#      layer, size = degree; labels on every miRNA and the genes of highest
#      degree
#   c  Layers: circle area = features with edges; line width = density of the
#      edges between two layers or within one (loop); number = edges
#   d  Mean shortest path between the nodes of every pair of layers
#   e  Bridges: participation across layers against degree; labels on the
#      nodes of highest betweenness
#   f  Hubs of each layer: the nodes with the highest PageRank in the whole
#      network; bold (black outline) if they are also bridges of panel e
# The degree distribution of each layer is Supplementary Figure S2a; the Leiden
# communities are Supplementary Figure S3.
# Panels c-f: from the tables of rule network_topology (topology_panels.R).
# The layer of the genes is called "RNA" (theme_pub.R).
# Output: results/plots/Figura1_networks.pdf and .jpeg (double column).
# Run by Snakemake (rule plot_figure1).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
  library(patchwork)
})
source(snakemake@input[["theme"]])
source(snakemake@input[["network_drawing"]])
source(snakemake@input[["topology_panels"]])

conditions <- unlist(snakemake@params[["conditions"]])


# ---- a. Features selected in one condition or in both ------------------------------

# SGCCA tables: resources/sgcca/<layer>_<condition>_data_networks.tsv
blocks <- tibble(file = unlist(snakemake@input[["blocks"]])) |>
  extract(
    file, c("layer", "condition"),
    regex = "([^/_]+)_([^/_]+)_data_networks\\.tsv$", remove = FALSE
  )
stopifnot(!anyNA(blocks$layer), all(blocks$layer %in% LAYER_ORDER),
          all(blocks$condition %in% CONDITION_ORDER))

# One row per feature of each table
features <- blocks |>
  mutate(feature = map(file, \(f) read_tsv(f, col_select = 1, show_col_types = FALSE)[[1]])) |>
  dplyr::select(layer, condition, feature) |>
  unnest(feature)

sharing <- features |>
  group_by(layer, feature) |>
  summarise(sharing = if (n_distinct(condition) == 2) "both" else first(condition), .groups = "drop") |>
  count(layer, sharing) |>
  complete(layer, sharing = SHARING_ORDER, fill = list(n = 0L)) |>
  mutate(sharing = factor(sharing, SHARING_ORDER)) |>
  arrange(layer, sharing) |>
  group_by(layer) |>
  mutate(
    prop = n / sum(n),
    # Middle of each segment (stacked in SHARING_ORDER from the bottom)
    mid = cumsum(prop) - prop / 2
  ) |>
  ungroup() |>
  mutate(layer = factor(layer, LAYER_ORDER))
print(sharing)

# One vertical bar per layer: 100% = features of the layer selected in at least
# one condition
panel_a <- ggplot(sharing, aes(layer, prop, fill = sharing)) +
  # key_glyph: circles in the legend
  geom_col(width = 0.65, position = position_stack(reverse = TRUE), key_glyph = "point") +
  # Counts of control only and AD only inside their segment
  geom_text(
    data = filter(sharing, sharing != "both", n > 0),
    aes(y = mid, label = format_n(n)),
    size = PUB_LABEL_SIZE * 0.9, colour = "white", family = PUB_FONT
  ) +
  # Features in both: a thin segment, so the count goes beside the bar
  geom_text(
    data = filter(sharing, sharing == "both"),
    aes(x = as.numeric(layer) + 0.36, y = mid, label = format_n(n)),
    size = PUB_LABEL_SIZE, colour = INK, fontface = "bold", family = PUB_FONT, hjust = 0
  ) +
  scale_x_discrete(labels = LAYER_LABELS) +
  scale_y_continuous(labels = \(x) paste0(x * 100, "%"), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_sharing(guide = guide_legend(nrow = 1, title.position = "top",
                                          override.aes = list(shape = 21, size = 2.5, colour = NA))) +
  labs(x = NULL, y = "Selected features (%)") +
  coord_cartesian(clip = "off") +
  theme_pub() +
  theme(
    legend.position = "bottom",
    # Legend at the left edge of the panel (not centred under the bars)
    legend.location = "plot",
    legend.justification = "left",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )


# ---- b. Multilayer networks ---------------------------------------------------------

network_files <- files_by_condition(unlist(snakemake@input[["networks"]]), conditions)
# Facet title: only the condition (the sizes of the networks are in Table 1)
panel_b <- networks_plot(network_files, snakemake@params[["top_genes"]],
                         snakemake@params[["seed"]], sizes = FALSE, legend = "right")


# ---- c-e. Layers, distances and bridges ------------------------------------------

layers <- read_conditions(snakemake@input[["layers"]], conditions)
pairs <- read_conditions(snakemake@input[["pairs"]], conditions)
distances <- read_conditions(snakemake@input[["distances"]], conditions)
nodes <- read_conditions(snakemake@input[["nodes"]], conditions) |>
  filter(status == "connected")

panel_c <- layers_plot(layers, pairs)
panel_d <- distances_plot(distances)
# Colors of the layers: legend of panel b
panel_e <- bridges_plot(nodes, snakemake@params[["top_bridges"]], snakemake@params[["seed"]],
                        legend = FALSE, vertical = TRUE)


# ---- f. Hubs of each layer ------------------------------------------------------------

# Top nodes by PageRank in each layer; bold if also a bridge of panel e
panel_f <- hubs_plot(nodes, snakemake@params[["top_hubs"]],
                     top_bridges(nodes, snakemake@params[["top_bridges"]]), vertical = TRUE)


# ---- Figure -------------------------------------------------------------------------

heights <- c(ab = 70, cd = 52, ef = 112) # mm

# a (one narrow bar per layer) beside the networks
# free(type = "panel"): the legend under a does not shrink the networks
row_ab <- (free(panel_a, type = "panel") | panel_b) + plot_layout(widths = c(0.34, 1))
# The schematic wider than the 3 x 3 matrices
row_cd <- (panel_c | panel_d) + plot_layout(widths = c(1.6, 1))
# Bridges and hubs side by side, each with control above AD
row_ef <- (panel_e | panel_f) + plot_layout(widths = c(1, 1.2))

figure <- free(row_ab) / free(row_cd) / free(row_ef) +
  plot_layout(heights = heights) +
  plot_annotation(tag_levels = "a")

save_figure(figure, snakemake@output[["pdf"]], snakemake@output[["jpeg"]],
            width = FIG_WIDTH[["double"]], height = sum(heights))

cat("\nFigure:", FIG_WIDTH[["double"]], "x", sum(heights), "mm\nDone\n")
