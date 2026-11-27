# plot_figure_s2.R
# Supplementary Figure S2, control and AD side by side.
#   a  Degree distribution of each layer: fraction of the nodes of the layer
#      with degree >= k, log-log (topology_panels.R). Only the nodes with edges
#   b  Mutual information (ARACNe-AP) of the edges of each type. Violins for
#      the types with at least 20 edges (black point = median); the other types
#      as points. Compare edge types within a condition: the number of samples
#      differs between conditions.
#   c  Real network against random networks with the same degree of every node
#      within each edge type (rule network_null): distribution of each metric in
#      the random networks and the value of the real one (line), with its z-score
# The layer of the genes is called "RNA" (theme_pub.R).
# Output: results/plots/FiguraS2_topology.pdf and .jpeg (double column).
# Run by Snakemake (rule plot_figure_s2).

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
source(snakemake@input[["network_drawing"]]) # files_by_condition()
source(snakemake@input[["topology_panels"]]) # read_conditions(), degree_plot()

conditions <- unlist(snakemake@params[["conditions"]])
seed <- snakemake@params[["seed"]]


# ---- a. Degree distribution by layer ------------------------------------------------

nodes <- read_conditions(snakemake@input[["nodes"]], conditions) |>
  filter(status == "connected")
panel_a <- degree_plot(nodes, legend = TRUE)


# ---- b. Mutual information by edge type ---------------------------------------------------

pairs <- read_conditions(snakemake@input[["pairs"]], conditions)
edges <- read_conditions(snakemake@input[["networks"]], conditions)

# "methyl-rnaseq" -> "CpG–RNA", in the order of the pairs of layers
edge_types <- pairs |>
  distinct(edge_type, layer_a, layer_b) |>
  mutate(label = paste(LAYER_NODE[layer_a], LAYER_NODE[layer_b], sep = "–"))
edge_type_labels <- setNames(edge_types$label, edge_types$edge_type)

mi <- edges |>
  mutate(edge_type = factor(edge_type, intersect(edge_types$edge_type, unique(edge_type)))) |>
  add_count(condition, edge_type)
print(count(mi, condition, edge_type))

min_violin <- 20
dodge <- position_dodge(width = 0.8)

panel_b <- ggplot(mi, aes(edge_type, MI, fill = condition)) +
  geom_violin(data = filter(mi, n >= min_violin), position = dodge, scale = "width",
              width = 0.75, linewidth = 0.2, colour = INK_SECONDARY) +
  stat_summary(data = filter(mi, n >= min_violin), fun = median, geom = "point",
               position = dodge, size = 0.5, colour = INK, show.legend = FALSE) +
  geom_point(data = filter(mi, n < min_violin), aes(colour = condition),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = seed),
             size = 0.4, show.legend = FALSE) +
  scale_x_discrete(labels = \(x) sub("–", "–\n", edge_type_labels[x])) +
  scale_fill_condition() +
  scale_colour_manual(values = COL_CONDITION, guide = "none") +
  labs(x = "Edge type", y = "Mutual information") +
  theme_pub()


# ---- c. Real network against random networks ----------------------------------------------

METRIC_LABELS <- c(
  clustering_global = "Clustering (global)",
  assortativity = "Degree assortativity",
  mean_distance = "Mean shortest path",
  modularity = "Modularity (Leiden)"
)

null_model <- read_conditions(snakemake@input[["null_model"]], conditions) |>
  pivot_longer(all_of(names(METRIC_LABELS)), names_to = "metric", values_to = "value") |>
  mutate(metric = factor(metric, names(METRIC_LABELS)))
null_summary <- read_conditions(snakemake@input[["null_summary"]], conditions) |>
  mutate(
    metric = factor(metric, names(METRIC_LABELS)),
    label = sprintf("z = %.1f", z)
  )
print(as.data.frame(null_summary))

panel_c <- ggplot(filter(null_model, network == "random"), aes(value, fill = condition)) +
  geom_histogram(bins = 30, colour = NA, alpha = 0.8) +
  geom_vline(data = null_summary, aes(xintercept = observed, colour = condition), linewidth = 0.5) +
  geom_text(data = null_summary, aes(x = observed, y = Inf, label = label),
            hjust = 1.1, vjust = 1.5, size = PUB_LABEL_SIZE, family = PUB_FONT, colour = INK) +
  facet_grid(condition ~ metric, scales = "free",
             labeller = labeller(condition = CONDITION_LABELS, metric = METRIC_LABELS)) +
  scale_x_continuous(n.breaks = 3) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  scale_fill_condition(guide = "none") +
  scale_colour_manual(values = COL_CONDITION, guide = "none") +
  labs(x = "Value (histogram: random networks; line: real network)", y = "Random networks") +
  theme_pub()


# ---- Figure -----------------------------------------------------------------------------

heights <- c(ab = 65, c = 60) # mm
row_ab <- (panel_a | panel_b) + plot_layout(widths = c(1, 1.1))
figure <- free(row_ab) / free(panel_c) +
  plot_layout(heights = heights) +
  plot_annotation(tag_levels = "a")

save_figure(figure, snakemake@output[["pdf"]], snakemake@output[["jpeg"]],
            width = FIG_WIDTH[["double"]], height = sum(heights))

cat("Figure:", FIG_WIDTH[["double"]], "x", sum(heights), "mm\nDone\n")
