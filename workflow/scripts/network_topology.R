# network_topology.R
# Topology of the multilayer network of one condition (adapted from
# network_metrics.R of AD_TF_msex). Only the nodes with edges (status
# "connected"); the dummy nodes have no edges by construction.
# Three levels:
#   whole network  every layer together, as one network ("all")
#   gene layer     the subgraph of the genes and their gene-gene edges ("rnaseq");
#                  the only layer with a network of its own: CpG-CpG edges were
#                  removed and the miRNA layer has ~10 nodes
#   between layers the blocks of edges of every pair of layers
# Outputs (results/04_network_topology/):
#   globalMetrics  one row per scope (all, rnaseq): nodes, edges, density,
#                  components, giant component, clustering (global and mean
#                  local), degree assortativity, mean distance, diameter,
#                  degree (mean, median, sd, max), max k-core, Leiden
#                  modularity, number of communities and size of the largest
#   layers         one row per layer: features selected by SGCCA, features
#                  with edges (and %), degree of its nodes
#   layerPairs     one row per pair of layers (within and between layers):
#                  edges, possible pairs among the nodes with edges, density
#   layerDistances one row per pair of layers (both orders): mean and median
#                  shortest path between their nodes
#   nodeMetrics    every node of nodes_<condition>.tsv (with status). For the
#                  connected: degree, neighbors in each layer, participation
#                  across layers, betweenness, PageRank, coreness and Leiden
#                  community of the whole network (1 = largest), and for genes
#                  the PageRank within the gene layer; NA for dummy
# Run by Snakemake (rule network_topology).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
  library(igraph)
})

layers <- unlist(snakemake@params[["layers"]])
remove_within_layer <- unlist(snakemake@params[["remove_within_layer"]])
resolution <- snakemake@params[["resolution"]]
seed <- snakemake@params[["seed"]]

edges <- read_tsv(snakemake@input[["network"]], show_col_types = FALSE)
nodes <- read_tsv(snakemake@input[["nodes"]], show_col_types = FALSE)
connected <- filter(nodes, status == "connected")
stopifnot(setequal(connected$feature, c(edges$feature_a, edges$feature_b)))

# SGCCA tables of this condition: <layer>_<condition>_data_networks.tsv
blocks <- unlist(snakemake@input[["blocks"]])
selected <- map(layers, \(layer) {
  file <- grep(paste0("/", layer, "_[^/]+_data_networks\\.tsv$"), blocks, value = TRUE)
  stopifnot(length(file) == 1)
  tibble(layer = layer, n_selected = nrow(read_tsv(file, col_select = 1, show_col_types = FALSE)))
}) |>
  bind_rows()


# ---- Helpers -------------------------------------------------------------------

# Undirected graph; vertices = the features of 'vertices' (only the IDs go into
# igraph: its vertex attribute 'name' is the ID)
graph_of <- function(edges, vertices) {
  graph_from_data_frame(dplyr::select(edges, feature_a, feature_b),
                        directed = FALSE, vertices = dplyr::select(vertices, feature))
}

# Leiden communities (as in AD_TF_msex), renumbered by size (1 = largest)
leiden <- function(graph) {
  set.seed(seed)
  partition <- cluster_leiden(
    graph,
    objective_function = "modularity",
    resolution = resolution,
    n_iterations = -1 # repeat until the partition stops changing
  )
  membership <- as.integer(membership(partition))
  by_size <- as.integer(names(sort(table(membership), decreasing = TRUE)))
  match(membership, by_size)
}

global_metrics <- function(graph, scope) {
  components <- components(graph)
  degree <- degree(graph)
  community <- leiden(graph)
  tibble(
    scope = scope,
    n_nodes = vcount(graph),
    n_edges = ecount(graph),
    density = edge_density(graph),
    n_components = components$no,
    giant_component_fraction = max(components$csize) / vcount(graph),
    clustering_global = transitivity(graph, type = "global"),
    # Mean over the nodes with degree >= 2 (the local clustering of a node with
    # one neighbor is not defined): most CpGs are left out
    clustering_local_mean = transitivity(graph, type = "localaverage"),
    assortativity = assortativity_degree(graph, directed = FALSE),
    # Path lengths: cheap here (~1,000 nodes); within the giant component
    mean_distance = mean_distance(graph, directed = FALSE, unconnected = TRUE),
    diameter = diameter(graph, directed = FALSE, unconnected = TRUE),
    degree_mean = mean(degree),
    degree_median = median(degree),
    degree_sd = sd(degree),
    degree_max = max(degree),
    kcore_max = max(coreness(graph)),
    modularity = modularity(graph, community),
    n_communities = max(community),
    largest_community = max(tabulate(community))
  )
}


# ---- Whole network and gene layer ------------------------------------------------

graph <- graph_of(edges, connected)
gene_edges <- filter(edges, layer_a == "rnaseq", layer_b == "rnaseq")
gene_graph <- graph_of(gene_edges, filter(connected, feature %in% c(gene_edges$feature_a, gene_edges$feature_b)))

global <- bind_rows(global_metrics(graph, "all"), global_metrics(gene_graph, "rnaseq"))
print(as.data.frame(global))


# ---- Nodes ---------------------------------------------------------------------------

# Neighbors of every node in each layer (both directions of each edge)
neighbors <- bind_rows(
  dplyr::select(edges, feature = feature_a, neighbor_layer = layer_b),
  dplyr::select(edges, feature = feature_b, neighbor_layer = layer_a)
) |>
  count(feature, neighbor_layer) |>
  mutate(neighbor_layer = factor(neighbor_layer, layers)) |>
  complete(feature, neighbor_layer, fill = list(n = 0L)) |>
  pivot_wider(names_from = neighbor_layer, values_from = n, names_prefix = "neighbors_")

node_metrics <- tibble(
  feature = V(graph)$name,
  degree = degree(graph),
  betweenness = betweenness(graph, directed = FALSE, normalized = TRUE),
  pagerank = page_rank(graph)$vector,
  coreness = coreness(graph),
  community = leiden(graph)
) |>
  left_join(neighbors, by = "feature") |>
  # PageRank of each gene within the gene layer (hubs of the gene-gene subgraph);
  # NA for CpGs, miRNAs and genes without gene-gene edges
  left_join(tibble(feature = V(gene_graph)$name, pagerank_rnaseq = page_rank(gene_graph)$vector),
            by = "feature")

# Participation across layers: P = 1 - sum over layers of (neighbors in the
# layer / degree)^2. 0 = every neighbor in one layer; max 2/3 with 3 layers
neighbor_cols <- paste0("neighbors_", layers)
node_metrics <- node_metrics |>
  mutate(participation = 1 - rowSums((pick(all_of(neighbor_cols)) / degree)^2))
stopifnot(
  all(rowSums(node_metrics[neighbor_cols]) == node_metrics$degree),
  all(node_metrics$degree == connected$degree[match(node_metrics$feature, connected$feature)])
)

node_table <- nodes |>
  dplyr::select(-degree) |>
  left_join(node_metrics, by = "feature") |>
  mutate(degree = coalesce(degree, 0L)) |>
  relocate(degree, all_of(neighbor_cols), participation, .after = status)


# ---- Layers and pairs of layers ----------------------------------------------------------

layer_table <- connected |>
  left_join(dplyr::select(node_metrics, feature, degree_net = degree), by = "feature") |>
  group_by(layer) |>
  summarise(
    n_connected = n(),
    degree_mean = mean(degree_net),
    degree_median = median(degree_net),
    degree_max = max(degree_net),
    .groups = "drop"
  ) |>
  right_join(selected, by = "layer") |>
  mutate(
    n_connected = coalesce(n_connected, 0L),
    pct_connected = 100 * n_connected / n_selected
  ) |>
  relocate(n_selected, .after = layer) |>
  arrange(match(layer, layers))
print(as.data.frame(layer_table))

# Every pair of layers in the order of config.yaml (methyl-methyl,
# methyl-rnaseq, ...): the edge types of filter_edges.R
n_connected <- setNames(layer_table$n_connected, layer_table$layer)
pairs <- expand_grid(i = seq_along(layers), j = seq_along(layers)) |>
  filter(i <= j) |>
  transmute(layer_a = layers[i], layer_b = layers[j], edge_type = paste(layer_a, layer_b, sep = "-"))

pair_table <- pairs |>
  left_join(count(edges, edge_type, name = "n_edges"), by = "edge_type") |>
  mutate(
    n_edges = coalesce(n_edges, 0L),
    within_layer = layer_a == layer_b,
    # Removed by filter_edges (CpG-CpG): density NA, not 0
    removed = within_layer & layer_a %in% remove_within_layer,
    possible_pairs = if_else(
      within_layer,
      n_connected[layer_a] * (n_connected[layer_a] - 1) / 2,
      n_connected[layer_a] * n_connected[layer_b]
    ),
    density = if_else(possible_pairs > 0 & !removed, n_edges / possible_pairs, NA_real_)
  )
stopifnot(sum(pair_table$n_edges) == nrow(edges))
print(as.data.frame(pair_table))

# Shortest paths between the nodes of every pair of layers (both orders), over
# every pair of different nodes; unreachable pairs (other component) left out
distance_matrix <- distances(graph)
node_layer <- connected$layer[match(V(graph)$name, connected$feature)]
distance_table <- expand_grid(layer_a = layers, layer_b = layers) |>
  mutate(d = map2(layer_a, layer_b, \(a, b) {
    d <- distance_matrix[node_layer == a, node_layer == b, drop = FALSE]
    if (a == b) d <- d[upper.tri(d)] # each pair once, not the node with itself
    d[is.finite(d)]
  })) |>
  mutate(
    n_pairs = lengths(d),
    mean_distance = map_dbl(d, \(x) if (length(x)) mean(x) else NA_real_),
    median_distance = map_dbl(d, \(x) if (length(x)) median(x) else NA_real_)
  ) |>
  dplyr::select(-d)
print(as.data.frame(distance_table))


# ---- Output ------------------------------------------------------------------------------

write_tsv(global, snakemake@output[["global_"]])
write_tsv(layer_table, snakemake@output[["layers"]])
write_tsv(pair_table, snakemake@output[["pairs"]])
write_tsv(distance_table, snakemake@output[["distances"]])
write_tsv(node_table, snakemake@output[["nodes"]], na = "NA")

cat("\nDone\n")
