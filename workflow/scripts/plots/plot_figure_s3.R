# plot_figure_s3.R
# Supplementary Figure S3. Leiden communities of the multilayer networks.
#   a, b  Nodes of each layer in every community (C1 = largest) of control (a)
#         and AD (b)
#   c, d  Network of the communities of control (c) and AD (d): one donut per
#         community (area = its nodes; ring = share of CpG sites, RNAs and
#         miRNAs; centre dark grey if a GO BP term is enriched in its genes,
#         white if not); one line between two communities with edges between
#         them (width = number of edges). Label: community number and its most
#         significant GO BP term (rule community_enrichment). Layout:
#         Fruchterman-Reingold weighted by the edges between communities
# Output: results/plots/FiguraS3_communities.pdf and .jpeg (double column).
# Run by Snakemake (rule plot_figure_s3).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
  library(igraph)
  library(patchwork)
})
source(snakemake@input[["theme"]])
source(snakemake@input[["network_drawing"]]) # files_by_condition() and ggrepel
source(snakemake@input[["topology_panels"]]) # read_conditions()

conditions <- unlist(snakemake@params[["conditions"]])
seed <- snakemake@params[["seed"]]

nodes <- read_conditions(snakemake@input[["nodes"]], conditions) |>
  filter(status == "connected")
edges <- read_conditions(snakemake@input[["networks"]], conditions)
enrichment <- read_conditions(snakemake@input[["enrichment"]], conditions)

# Most significant GO BP term of each community
top_term <- enrichment |>
  mutate(community = as.integer(as.character(Cluster))) |>
  group_by(condition, community) |>
  slice_min(p.adjust, n = 1, with_ties = FALSE) |>
  ungroup() |>
  dplyr::select(condition, community, term = Description, padj = p.adjust)

# One network of communities per condition, with its layout
community_network <- function(cond) {
  members <- filter(nodes, condition == cond) |> dplyr::select(feature, community, layer)
  modules <- members |>
    count(community, name = "size") |>
    left_join(count(members, community, layer) |>
                pivot_wider(names_from = layer, values_from = n, values_fill = 0),
              by = "community") |>
    left_join(filter(top_term, condition == cond) |> dplyr::select(-condition), by = "community") |>
    mutate(
      enriched = !is.na(term),
      # Long terms in two lines
      label = if_else(enriched,
                      paste0("C", community, ": ", map_chr(term, \(t) paste(strwrap(t, 28), collapse = "\n"))),
                      paste0("C", community))
    )

  # Edges between two different communities, counted
  links <- filter(edges, condition == cond) |>
    left_join(dplyr::select(members, feature_a = feature, community_a = community), by = "feature_a") |>
    left_join(dplyr::select(members, feature_b = feature, community_b = community), by = "feature_b") |>
    filter(community_a != community_b) |>
    transmute(from = pmin(community_a, community_b), to = pmax(community_a, community_b)) |>
    count(from, to, name = "edges")

  g <- graph_from_data_frame(links, directed = FALSE,
                             vertices = dplyr::select(modules, community))
  set.seed(seed)
  xy <- layout_with_fr(g, weights = log1p(E(g)$edges))
  xy <- sweep(xy, 2, (apply(xy, 2, max) + apply(xy, 2, min)) / 2)
  xy <- xy / max(abs(xy))
  modules <- modules |>
    mutate(x = xy[match(community, as.integer(V(g)$name)), 1],
           y = xy[match(community, as.integer(V(g)$name)), 2],
           condition = cond)
  links <- links |>
    left_join(dplyr::select(modules, from = community, x, y), by = "from") |>
    left_join(dplyr::select(modules, to = community, xend = x, yend = y), by = "to") |>
    mutate(condition = cond)
  cat(cond, ":", nrow(modules), "communities,", nrow(links), "pairs of communities with edges\n")
  list(modules = modules, links = links)
}

networks <- map(intersect(CONDITION_ORDER, conditions), community_network)
modules <- map(networks, "modules") |> list_rbind() |>
  mutate(condition = factor(condition, CONDITION_ORDER))
links <- map(networks, "links") |> list_rbind() |>
  mutate(condition = factor(condition, CONDITION_ORDER))
print(as.data.frame(dplyr::select(modules, condition, community, size, label)))

# ---- Donuts: share of each layer in every community ----------------------------------

r_max <- 0.13 # radius of the largest community (layout scaled to [-1, 1])
hole <- 0.55 # inner radius / outer radius

# Points of a ring sector from fraction 'start' to 'end' (clockwise from the top)
ring_sector <- function(x, y, r, start, end, n = 60) {
  t <- pi / 2 - 2 * pi * seq(start, end, length.out = max(2, ceiling(n * (end - start)) + 1))
  tibble(px = c(x + r * cos(t), rev(x + hole * r * cos(t))),
         py = c(y + r * sin(t), rev(y + hole * r * sin(t))))
}

modules <- modules |>
  mutate(r = r_max * sqrt(size / max(size))) # same scale in both conditions
for (layer in LAYER_ORDER) if (!layer %in% names(modules)) modules[[layer]] <- 0L

sectors <- modules |>
  pivot_longer(all_of(LAYER_ORDER), names_to = "part", values_to = "n") |>
  filter(n > 0) |>
  group_by(condition, community) |>
  mutate(end = cumsum(n) / sum(n), start = end - n / sum(n)) |>
  ungroup() |>
  mutate(id = paste(condition, community, part),
         path = pmap(list(x, y, r, start, end), ring_sector)) |>
  dplyr::select(condition, id, part, path) |>
  unnest(path)

# Centre of each donut: dark if a GO BP term is enriched in its genes
centres <- modules |>
  mutate(id = paste(condition, community),
         part = if_else(enriched, "enriched", "none")) |>
  dplyr::select(condition, id, part, x, y, r)
centre_paths <- centres |>
  mutate(path = pmap(list(x, y, r), \(x, y, r) {
    t <- seq(0, 2 * pi, length.out = 60)
    tibble(px = x + hole * r * cos(t), py = y + hole * r * sin(t))
  })) |>
  dplyr::select(condition, id, part, path) |>
  unnest(path)

PART_COLOURS <- c(COL_LAYER, enriched = INK_SECONDARY, none = "white")
PART_LABELS <- c(enriched = "GO BP term enriched", none = "No enriched term")
edge_limits <- range(links$edges) # same line widths in both networks
label_seed <- seed # placement of the labels (ggrepel)

# One network of communities; panels a (control) and b (AD)
community_plot <- function(cond) {
  ggplot() +
    geom_segment(data = filter(links, condition == cond),
                 aes(x, y, xend = xend, yend = yend, linewidth = edges),
                 colour = COL_NEUTRAL, alpha = 0.5, lineend = "round") +
    geom_polygon(data = filter(sectors, condition == cond),
                 aes(px, py, group = id, fill = part), colour = "white", linewidth = 0.15) +
    geom_polygon(data = filter(centre_paths, condition == cond),
                 aes(px, py, group = id, fill = part), colour = "grey60", linewidth = 0.15) +
    # Communities without a term: only "C<n>", just above the donut
    geom_text(data = filter(modules, condition == cond, !enriched),
              aes(x, y + r + 0.05, label = label),
              size = PUB_LABEL_SIZE * 0.85, family = PUB_FONT, colour = INK_SECONDARY, vjust = 0) +
    # Communities with a term: name in bold, placed away from every donut (the
    # communities without a term are obstacles with an empty label); white halo
    geom_text_repel(
      data = filter(modules, condition == cond) |> mutate(label = if_else(enriched, label, "")),
      aes(x, y, label = label, point.size = r * 70),
      size = PUB_LABEL_SIZE * 0.9, family = PUB_FONT, fontface = "bold", colour = INK,
      bg.colour = "white", bg.r = 0.12, lineheight = 0.9,
      box.padding = 0.5, point.padding = 0.15, min.segment.length = 0,
      segment.size = 0.2, segment.colour = INK, max.overlaps = Inf, seed = label_seed
    ) +
    # Legend only for the centre (the ring has the colours of the layers, as in Figure 1)
    scale_fill_manual(values = PART_COLOURS, labels = PART_LABELS,
                      breaks = c("enriched", "none"), name = NULL) +
    scale_linewidth_continuous(range = c(0.2, 3), limits = edge_limits,
                               name = "Edges between\ncommunities") +
    guides(fill = guide_legend(override.aes = list(colour = "grey60"), order = 1)) +
    coord_equal(xlim = c(-1.2, 1.2), ylim = c(-1.15, 1.2), clip = "off") +
    labs(title = CONDITION_LABELS[[cond]]) +
    theme_void(base_size = PUB_BASE_SIZE, base_family = PUB_FONT) +
    theme(
      plot.title = element_text(size = PUB_BASE_SIZE + 1, face = "bold", hjust = 0.5),
      plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"),
      legend.key.size = unit(3.5, "mm"),
      legend.title.position = "top",
      plot.margin = margin(3, 3, 3, 3, "mm")
    )
}

# ---- a, b. Layers of the communities ---------------------------------------------------

composition <- nodes |>
  count(condition, community, layer) |>
  mutate(layer = factor(layer, LAYER_ORDER))
n_max <- max(summarise(composition, n = sum(n), .by = c(condition, community))$n)

# One bar per community (C1 = largest, on the left), stacked by layer; the same
# y axis in both conditions
bars_plot <- function(cond) {
  d <- filter(composition, condition == cond) |>
    mutate(community = factor(paste0("C", community), paste0("C", sort(unique(community)))))
  ggplot(d, aes(community, n, fill = layer)) +
    geom_col(width = 0.75, position = position_stack(reverse = TRUE)) +
    scale_y_continuous(limits = c(0, n_max), expand = expansion(mult = c(0, 0.05))) +
    scale_fill_manual(values = COL_LAYER, labels = LAYER_LABELS, name = NULL) +
    labs(x = "Leiden community", y = "Nodes", title = CONDITION_LABELS[[cond]]) +
    theme_pub() +
    theme(
      axis.text.x = element_text(size = PUB_BASE_SIZE - 1, angle = 90, vjust = 0.5, hjust = 1),
      plot.title = element_text(size = PUB_BASE_SIZE + 1, face = "bold", hjust = 0.5)
    )
}


# ---- Figure -----------------------------------------------------------------------------

shown <- intersect(CONDITION_ORDER, conditions)
bars <- map(shown, bars_plot)
networks <- map(shown, community_plot)
heights <- c(ab = 50, cd = 100) # mm

# Each column one condition: bars (a, b) above its network (c, d); legends
# collected at the bottom, so that the networks use the whole width
figure <- (bars[[1]] | bars[[2]]) / (networks[[1]] | networks[[2]]) +
  plot_layout(heights = heights, guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", legend.box = "horizontal")
height <- sum(heights) + 12 # legends

save_figure(figure, snakemake@output[["pdf"]], snakemake@output[["jpeg"]],
            width = FIG_WIDTH[["double"]], height = height)
cat("Figure:", FIG_WIDTH[["double"]], "x", height, "mm\nDone\n")
