# Drawing of the multilayer networks, shared by plot_networks.R and
# plot_figure1.R (panel a); plot_figure2.R uses files_by_condition(). Source it after theme_pub.R.
#
# igraph builds each graph and its layout (Fruchterman-Reingold, fixed seed:
# same picture every run); ggplot draws it, with ggrepel so that the labels do
# not overlap. Only nodes with at least one edge. Color = layer, size = degree
# (same scale in every network). Labels: every miRNA and the top_genes genes
# with the highest degree (gene symbol), with a black outline.
# Input: the networks with names (rule annotate_networks).

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(igraph)
  library(ggrepel)
})

# The file of every condition among the inputs (..._<condition>.tsv), named by
# condition, in the order of CONDITION_ORDER (control first)
files_by_condition <- function(files, conditions) {
  conditions <- intersect(CONDITION_ORDER, conditions)
  files <- sapply(conditions, \(condition) {
    file <- grep(paste0("_", condition, "\\.tsv$"), files, value = TRUE)
    stopifnot(length(file) == 1)
    file
  })
  setNames(files, conditions)
}

# Nodes (with layout) and edges (with the coordinates of both ends) of one network
network_layout <- function(file, condition, top_genes, seed) {
  edges <- read_tsv(file, show_col_types = FALSE)
  nodes <- bind_rows(
    dplyr::select(edges, id = feature_a, label = name_a, layer = layer_a),
    dplyr::select(edges, id = feature_b, label = name_b, layer = layer_b)
  ) |>
    distinct()
  stopifnot(!anyDuplicated(nodes$id))

  # Only the IDs go into igraph: its vertex attribute 'name' is the ID
  g <- graph_from_data_frame(dplyr::select(edges, feature_a, feature_b),
                             directed = FALSE, vertices = dplyr::select(nodes, id))
  set.seed(seed)
  xy <- layout_with_fr(g)
  # Centered and scaled to [-1, 1] keeping its shape, so networks share the axes
  xy <- sweep(xy, 2, (apply(xy, 2, max) + apply(xy, 2, min)) / 2)
  xy <- xy / max(abs(xy))

  nodes <- tibble(id = V(g)$name, x = xy[, 1], y = xy[, 2], degree = degree(g)) |>
    left_join(nodes, by = "id")

  top <- nodes |>
    filter(layer == "rnaseq") |>
    slice_max(degree, n = top_genes, with_ties = FALSE) |>
    pull(id)
  nodes <- nodes |>
    mutate(condition = condition, labeled = layer == "mirna" | id %in% top)

  segments <- edges |>
    left_join(dplyr::select(nodes, feature_a = id, x, y), by = "feature_a") |>
    left_join(dplyr::select(nodes, feature_b = id, xend = x, yend = y), by = "feature_b") |>
    mutate(condition = condition)

  cat(condition, ":", nrow(nodes), "nodes,", nrow(edges), "edges; labeled genes:",
      paste(nodes$label[nodes$id %in% top], collapse = ", "), "\n")
  list(nodes = nodes, segments = segments)
}

# One ggplot with one facet per condition (files: named by condition).
# sizes: the facet title also gives the nodes of each layer and the edges.
# legend: "bottom" (horizontal) or "right" (vertical)
networks_plot <- function(files, top_genes, seed, sizes = TRUE, legend = "bottom") {
  networks <- lapply(names(files), \(condition) {
    network_layout(files[[condition]], condition, top_genes, seed)
  })
  nodes <- bind_rows(lapply(networks, `[[`, "nodes"))
  segments <- bind_rows(lapply(networks, `[[`, "segments"))

  # Facet title: the condition and the size of its network
  panel_of <- nodes |>
    count(condition, layer) |>
    pivot_wider(names_from = layer, values_from = n, values_fill = 0) |>
    left_join(count(segments, condition, name = "edges"), by = "condition") |>
    mutate(
      condition = factor(condition, CONDITION_ORDER),
      panel = if (sizes) {
        sprintf(
          "%s\n%s CpGs, %s RNAs, %s miRNAs; %s edges",
          CONDITION_LABELS[as.character(condition)], format_n(methyl),
          format_n(rnaseq), format_n(mirna), format_n(edges)
        )
      } else {
        CONDITION_LABELS[as.character(condition)]
      }
    ) |>
    arrange(condition)
  panel_levels <- panel_of$panel
  panel_of <- setNames(panel_of$panel, as.character(panel_of$condition))

  nodes <- nodes |>
    mutate(
      panel = factor(panel_of[condition], panel_levels),
      layer = factor(layer, LAYER_ORDER)
    ) |>
    # Drawn in this order: CpGs below, then genes, miRNAs and labeled nodes on top
    arrange(labeled, layer)
  segments <- mutate(segments, panel = factor(panel_of[condition], panel_levels))

  ggplot() +
    geom_segment(
      data = segments, aes(x = x, y = y, xend = xend, yend = yend),
      colour = COL_NEUTRAL, alpha = 0.25, linewidth = 0.1
    ) +
    geom_point(
      data = nodes,
      aes(x = x, y = y, size = degree, fill = layer, colour = labeled),
      shape = 21, stroke = 0.3
    ) +
    geom_text_repel(
      data = filter(nodes, labeled),
      aes(x = x, y = y, label = label),
      size = PUB_LABEL_SIZE * 0.85, family = PUB_FONT, colour = INK,
      box.padding = 0.3, point.padding = 0.2, min.segment.length = 0,
      segment.size = 0.15, segment.colour = INK_SECONDARY,
      max.overlaps = Inf, seed = seed
    ) +
    facet_wrap(~panel, nrow = 1) +
    scale_fill_manual(values = COL_LAYER, labels = LAYER_LABELS, name = NULL, drop = FALSE) +
    # Black outline only on the labeled nodes
    scale_colour_manual(values = c(`FALSE` = "transparent", `TRUE` = INK), guide = "none") +
    scale_size_continuous(range = c(0.4, 3), name = "Degree") +
    guides(
      fill = guide_legend(override.aes = list(size = 2.5, colour = "transparent"), order = 1),
      size = guide_legend(override.aes = list(fill = COL_NEUTRAL, colour = "transparent"), order = 2)
    ) +
    coord_equal() +
    theme_void(base_size = PUB_BASE_SIZE, base_family = PUB_FONT) +
    theme(
      strip.text = element_text(size = PUB_BASE_SIZE, lineheight = 1.1,
                                margin = margin(0, 0, 2, 0, "mm")),
      legend.position = legend,
      legend.direction = if (legend == "right") "vertical" else "horizontal",
      legend.text = element_text(size = PUB_BASE_SIZE),
      legend.title = element_text(size = PUB_BASE_SIZE),
      plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"),
      plot.margin = margin(2, 2, 2, 2, "mm")
    )
}
