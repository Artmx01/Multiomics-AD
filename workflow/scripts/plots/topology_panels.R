# Panels built from the tables of rule network_topology, shared by the figure
# scripts. Source it after theme_pub.R and network_drawing.R.
#   read_conditions()  the tables of every condition in one
#   layers_plot()      schematic of the layers and the density of their edges
#   degree_plot()      degree distribution of each layer, P(degree >= k)
#   distances_plot()   mean shortest path between the layers
#   bridges_plot()     participation across layers against degree
#   hubs_plot()        top nodes by PageRank in each layer, bridges marked

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
})

# The tables of every condition (files ..._<condition>.tsv) in one, with a
# column condition (factor, control first)
read_conditions <- function(files, conditions) {
  files_by_condition(unlist(files), conditions) |>
    imap(\(file, condition) {
      read_tsv(file, show_col_types = FALSE) |> mutate(condition = condition, .before = 1)
    }) |>
    list_rbind() |>
    mutate(condition = factor(condition, CONDITION_ORDER))
}

# One facet per condition: side by side (vertical = FALSE) or one above the other
facet_condition <- function(vertical = FALSE) {
  if (vertical) {
    facet_wrap(~condition, ncol = 1, labeller = as_labeller(CONDITION_LABELS))
  } else {
    facet_wrap(~condition, nrow = 1, labeller = as_labeller(CONDITION_LABELS))
  }
}

# Points of a circle of radius r around (x, y)
circle <- function(x, y, r, n = 60) {
  t <- seq(0, 2 * pi, length.out = n)
  tibble(px = x + r * cos(t), py = y + r * sin(t))
}


# ---- Layers and the density of their edges -------------------------------------

# One circle per layer, area = features with edges (the same scale in every
# condition); lines between layers and loops within one, width = density (edges
# / possible pairs among the nodes with edges); number = edges. The pairs
# removed by filter_edges (CpG-CpG) are a dashed loop, without a number.
# layers, pairs: layers_<condition>.tsv and layerPairs_<condition>.tsv
layers_plot <- function(layers, pairs) {
  # Position of every layer (a triangle); (dx, dy): where its loop goes, away
  # from the other layers
  position <- tibble(layer = LAYER_ORDER, x = c(0, 0.5, 1), y = c(0, 0.82, 0),
                     dx = c(-1, 0, 1), dy = c(0, 1, 0))
  r_max <- 0.2
  r_min <- 0.035
  loop_r <- 0.09

  layer_circles <- layers |>
    left_join(position, by = "layer") |>
    mutate(
      r = pmax(r_max * sqrt(n_connected / max(n_connected)), r_min),
      label = LAYER_LABELS[layer]
    )

  circles_path <- layer_circles |>
    mutate(path = pmap(list(x, y, r), circle)) |>
    dplyr::select(condition, layer, path) |>
    unnest(path)

  # Edges between two layers: a segment between the circles
  between <- pairs |>
    filter(!within_layer, n_edges > 0) |>
    left_join(dplyr::select(layer_circles, condition, layer_a = layer, x, y),
              by = c("condition", "layer_a")) |>
    left_join(dplyr::select(layer_circles, condition, layer_b = layer, xend = x, yend = y),
              by = c("condition", "layer_b"))

  # Edges within a layer: a loop outside its circle
  within <- pairs |>
    filter(within_layer) |>
    left_join(layer_circles, by = c("condition", "layer_a" = "layer")) |>
    mutate(
      cx = x + dx * (r + loop_r * 0.7),
      cy = y + dy * (r + loop_r * 0.7),
      label_x = x + dx * (r + 1.7 * loop_r + 0.04),
      label_y = y + dy * (r + 1.7 * loop_r + 0.04),
      # Text starts at the label point and goes away from the loop
      hjust = 0.5 - dx / 2,
      vjust = 0.5 - dy / 2,
      edge_text = format_n(n_edges)
    )
  loops_path <- within |>
    mutate(path = pmap(list(cx, cy, loop_r), circle)) |>
    dplyr::select(condition, edge_type, removed, density, path) |>
    unnest(path)

  # Layer names: below the circles of the bottom layers, beside the top one
  layer_labels <- layer_circles |>
    mutate(
      label_x = if_else(y > 0.5, x + r + 0.04, x),
      label_y = if_else(y > 0.5, y, y - pmax(r, loop_r) - 0.06),
      hjust = if_else(y > 0.5, 0, 0.5),
      vjust = if_else(y > 0.5, 0.5, 1)
    )

  ggplot() +
    geom_segment(data = between, aes(x = x, y = y, xend = xend, yend = yend, linewidth = density),
                 colour = INK_SECONDARY, lineend = "round") +
    geom_path(data = filter(loops_path, !removed),
              aes(px, py, group = edge_type, linewidth = density), colour = INK_SECONDARY) +
    geom_path(data = filter(loops_path, removed), aes(px, py, group = edge_type),
              colour = COL_NEUTRAL, linewidth = 0.25, linetype = "22") +
    geom_polygon(data = circles_path, aes(px, py, group = layer, fill = layer),
                 colour = "white", linewidth = 0.3) +
    # Number of edges: on the middle of the segment and beyond the loop
    geom_label(data = between, aes((x + xend) / 2, (y + yend) / 2, label = format_n(n_edges)),
               size = PUB_LABEL_SIZE, family = PUB_FONT, colour = INK, fill = "white",
               linewidth = 0, label.padding = unit(0.5, "mm")) +
    geom_text(data = filter(within, !removed),
              aes(label_x, label_y, label = edge_text, hjust = hjust, vjust = vjust),
              size = PUB_LABEL_SIZE, family = PUB_FONT, colour = INK) +
    geom_text(data = layer_labels,
              aes(label_x, label_y, label = label, hjust = hjust, vjust = vjust),
              size = PUB_LABEL_SIZE, family = PUB_FONT, colour = INK, lineheight = 0.9) +
    facet_condition() +
    scale_fill_manual(values = COL_LAYER, guide = "none") +
    scale_linewidth_continuous(name = "Density", range = c(0.2, 1.8), transform = "sqrt",
                               breaks = c(0.005, 0.05, 0.3),
                               guide = guide_legend(direction = "vertical")) +
    coord_equal(clip = "off") +
    scale_x_continuous(expand = expansion(add = c(0.12, 0.25))) +
    scale_y_continuous(expand = expansion(add = c(0.28, 0.25))) +
    theme_void(base_size = PUB_BASE_SIZE, base_family = PUB_FONT) +
    theme(
      strip.text = element_text(size = PUB_BASE_SIZE, face = "bold"),
      legend.position = "right",
      legend.text = element_text(size = PUB_BASE_SIZE),
      legend.title = element_text(size = PUB_BASE_SIZE),
      legend.key.size = unit(3, "mm"),
      plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"),
      plot.margin = margin(2, 2, 2, 2, "mm")
    )
}


# ---- Degree distribution by layer --------------------------------------------------

# P(degree >= k): fraction of the nodes of the layer with at least k neighbors,
# for every degree k of the layer; log-log axes.
# nodes: nodeMetrics_<condition>.tsv, only the connected nodes
degree_plot <- function(nodes, legend = TRUE) {
  ccdf <- nodes |>
    count(condition, layer, degree) |>
    group_by(condition, layer) |>
    arrange(desc(degree), .by_group = TRUE) |>
    mutate(p = cumsum(n) / sum(n)) |>
    ungroup() |>
    mutate(layer = factor(layer, LAYER_ORDER))

  ggplot(ccdf, aes(degree, p, colour = layer)) +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.5) +
    facet_condition() +
    scale_x_log10() +
    scale_y_log10(breaks = 10^(-3:0), labels = c("0.001", "0.01", "0.1", "1")) +
    scale_colour_manual(values = COL_LAYER, labels = LAYER_LABELS, name = NULL,
                        guide = if (legend) "legend" else "none") +
    labs(x = "Degree k", y = "P(degree ≥ k)") +
    theme_pub()
}


# ---- Mean distance between layers ----------------------------------------------------

# Mean shortest path between the nodes of every pair of layers (lower triangle
# with the diagonal: the matrix is symmetric). The value is written in each
# tile; the grey only helps to read it, so it has no colour bar.
# distances: layerDistances_<condition>.tsv
distances_plot <- function(distances) {
  tiles <- distances |>
    mutate(
      i = match(layer_a, LAYER_ORDER),
      j = match(layer_b, LAYER_ORDER),
      layer_a = factor(layer_a, LAYER_ORDER),
      layer_b = factor(layer_b, rev(LAYER_ORDER))
    ) |>
    filter(i >= j)

  ggplot(tiles, aes(layer_a, layer_b, fill = mean_distance)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.1f", mean_distance),
                  colour = mean_distance > mean(range(mean_distance))),
              size = PUB_LABEL_SIZE, family = PUB_FONT) +
    facet_condition() +
    scale_x_discrete(labels = LAYER_LABELS) +
    scale_y_discrete(labels = LAYER_LABELS) +
    scale_fill_gradient(low = "grey92", high = "grey25", guide = "none") +
    scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white"), guide = "none") +
    coord_equal() +
    labs(x = NULL, y = NULL, title = "Mean shortest path (steps)") +
    theme_pub() +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(angle = 30, hjust = 1),
      plot.title = element_text(size = PUB_BASE_SIZE, face = "plain", hjust = 0.5)
    )
}


# ---- Bridges between layers ---------------------------------------------------------

# Shorter labels: every miRNA is human except the viral ones (ebv-, kshv-...)
short_name <- function(x) sub("^hsa-", "", x)

# The top nodes of highest betweenness of each condition: the bridges
top_bridges <- function(nodes, top) {
  nodes |>
    group_by(condition) |>
    slice_max(betweenness, n = top, with_ties = FALSE) |>
    ungroup()
}

# Participation across layers against degree; labels on the top nodes of
# highest betweenness of each condition (miRNAs without the "hsa-" prefix).
# nodes: nodeMetrics_<condition>.tsv, only the connected nodes
# vertical: control above AD instead of side by side
bridges_plot <- function(nodes, top, seed, legend = TRUE, vertical = FALSE) {
  nodes <- mutate(nodes, layer = factor(layer, LAYER_ORDER))
  bridges <- top_bridges(nodes, top) |> mutate(name = short_name(name))

  ggplot(nodes, aes(degree, participation)) +
    geom_point(aes(fill = layer), shape = 21, colour = "transparent", size = 0.9, alpha = 0.6) +
    geom_point(data = bridges, aes(fill = layer), shape = 21, colour = INK, size = 1.2, stroke = 0.3) +
    geom_text_repel(
      data = bridges, aes(label = name),
      size = PUB_LABEL_SIZE * 0.85, family = PUB_FONT, colour = INK,
      box.padding = 0.3, point.padding = 0.1, min.segment.length = 0,
      segment.size = 0.15, segment.colour = INK_SECONDARY, max.overlaps = Inf, seed = seed
    ) +
    facet_condition(vertical) +
    scale_x_log10() +
    scale_fill_manual(values = COL_LAYER, labels = LAYER_LABELS, name = NULL,
                      guide = if (legend) "legend" else "none") +
    guides(fill = if (legend) {
      guide_legend(override.aes = list(size = 2.5, alpha = 1, colour = "transparent"))
    } else {
      "none"
    }) +
    labs(x = "Degree", y = "Participation across layers") +
    theme_pub()
}


# ---- Hubs of each layer ---------------------------------------------------------------

# The top nodes of highest PageRank (whole network) of each layer and condition,
# one facet each with its own axes. The hubs that are also bridges (top_bridges)
# have a black outline and a bold label.
# nodes: nodeMetrics_<condition>.tsv, only the connected nodes
# vertical: one row per layer and one column per condition (else one row per
# condition and one column per layer)
hubs_plot <- function(nodes, top, bridges, vertical = FALSE) {
  hubs <- nodes |>
    group_by(condition, layer) |>
    slice_max(pagerank, n = top, with_ties = FALSE) |>
    ungroup() |>
    mutate(
      bridge = paste(condition, feature) %in% paste(bridges$condition, bridges$feature),
      label = short_name(name),
      # One order per facet: condition and layer go into the factor, cut from the label
      key = paste(label, condition, layer, sep = "__"),
      layer = factor(layer, LAYER_ORDER)
    ) |>
    arrange(condition, layer, pagerank) |>
    mutate(key = factor(key, unique(key)))
  cat("Hubs that are also bridges:\n")
  print(as.data.frame(filter(hubs, bridge) |> dplyr::select(condition, layer, name)))

  strips <- labeller(layer = LAYER_LABELS, condition = CONDITION_LABELS, .multi_line = FALSE)
  facets <- if (vertical) {
    facet_wrap(~ layer + condition, ncol = 2, scales = "free", labeller = strips)
  } else {
    facet_wrap(~ condition + layer, ncol = 3, scales = "free", labeller = strips)
  }

  ggplot(hubs, aes(pagerank * 1000, key)) +
    geom_segment(aes(x = 0, xend = pagerank * 1000, yend = key, colour = layer), linewidth = 0.4) +
    geom_point(aes(fill = layer, colour = bridge, stroke = if_else(bridge, 0.5, 0)),
               shape = 21, size = 1.4) +
    # Name at the tip; bold if the hub is also a bridge
    geom_text(aes(label = label, fontface = if_else(bridge, "bold", "plain")),
              hjust = -0.15, size = PUB_LABEL_SIZE * 0.85, family = PUB_FONT, colour = INK) +
    facets +
    scale_x_continuous(n.breaks = 3, expand = expansion(mult = c(0, 0.9))) +
    scale_fill_manual(values = COL_LAYER, guide = "none") +
    scale_colour_manual(values = c(COL_LAYER, `FALSE` = "transparent", `TRUE` = INK), guide = "none") +
    labs(x = "PageRank in the whole network (× 1,000)", y = NULL) +
    theme_pub() +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.text = element_text(size = PUB_BASE_SIZE - 1)
    )
}
