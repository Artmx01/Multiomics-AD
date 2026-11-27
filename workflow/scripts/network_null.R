# network_null.R
# Null model of the multilayer network of one condition: n_rand random networks
# with the same nodes, the same number of edges of each type (CpG-RNA,
# RNA-RNA...) and the same degree of every node within each edge type. Each
# edge type is rewired on its own (edge switching, igraph::sample_degseq): an
# edge between two layers stays between those layers, so no CpG-CpG edge
# appears (they were removed from the real network).
# Metrics of every random network: global clustering, degree assortativity,
# mean shortest path, Leiden modularity (same settings as network_topology).
# The observed values are those of globalMetrics (scope "all"), the same as in
# Table 1.
# Outputs:
#   nullModel    one row per network (network = "observed" or "random"), one
#                column per metric
#   nullSummary  one row per metric: observed value, mean and sd of the random
#                networks, z-score and empirical two-sided p-value
# Run by Snakemake (rule network_null).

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

n_rand <- as.integer(snakemake@params[["n_rand"]])
resolution <- snakemake@params[["resolution"]]
seed <- snakemake@params[["seed"]]

edges <- read_tsv(snakemake@input[["network"]], show_col_types = FALSE) |>
  dplyr::select(feature_a, feature_b, layer_a, layer_b, edge_type)
features <- unique(c(edges$feature_a, edges$feature_b))

# One random network: every edge type rewired keeping the degrees
random_edges <- function() {
  edges |>
    split(edges$edge_type) |>
    map(\(e) {
      if (e$layer_a[1] == e$layer_b[1]) {
        # Within one layer: undirected graph with the same degrees
        g <- graph_from_data_frame(dplyr::select(e, feature_a, feature_b), directed = FALSE)
        r <- sample_degseq(degree(g), method = "edge.switching.simple")
        ids <- V(g)$name
      } else {
        # Between two layers: directed a -> b with out-degree = degree of the
        # feature of layer a and in-degree = degree of the feature of layer b,
        # so every random edge also goes from layer a to layer b
        k_a <- table(e$feature_a)
        k_b <- table(e$feature_b)
        r <- sample_degseq(
          out.deg = c(as.vector(k_a), rep(0, length(k_b))),
          in.deg = c(rep(0, length(k_a)), as.vector(k_b)),
          method = "edge.switching.simple"
        )
        ids <- c(names(k_a), names(k_b))
      }
      ends <- as_edgelist(r, names = FALSE)
      tibble(feature_a = ids[ends[, 1]], feature_b = ids[ends[, 2]])
    }) |>
    list_rbind()
}

metrics_of <- function(e) {
  graph <- graph_from_data_frame(e, directed = FALSE, vertices = tibble(feature = features))
  partition <- cluster_leiden(graph, objective_function = "modularity",
                              resolution = resolution, n_iterations = -1)
  tibble(
    clustering_global = transitivity(graph, type = "global"),
    assortativity = assortativity_degree(graph, directed = FALSE),
    mean_distance = mean_distance(graph, directed = FALSE, unconnected = TRUE),
    modularity = modularity(graph, membership(partition))
  )
}

metric_names <- c("clustering_global", "assortativity", "mean_distance", "modularity")
observed <- read_tsv(snakemake@input[["global_"]], show_col_types = FALSE) |>
  filter(scope == "all") |>
  dplyr::select(all_of(metric_names)) |>
  mutate(network = "observed")
stopifnot(nrow(observed) == 1)

set.seed(seed)
random <- map(seq_len(n_rand), \(i) {
  e <- random_edges()
  stopifnot(nrow(e) == nrow(edges))
  metrics_of(e) |> mutate(network = "random", replicate = i)
}) |>
  list_rbind()

null_model <- bind_rows(observed, random) |> relocate(network, replicate)

null_summary <- null_model |>
  pivot_longer(-c(network, replicate), names_to = "metric", values_to = "value") |>
  group_by(metric) |>
  summarise(
    observed = value[network == "observed"],
    null_mean = mean(value[network == "random"]),
    null_sd = sd(value[network == "random"]),
    # Two-sided: random networks at least as far from the null mean as the real one
    p_empirical = (sum(abs(value[network == "random"] - null_mean) >= abs(observed - null_mean)) + 1) /
      (sum(network == "random") + 1),
    .groups = "drop"
  ) |>
  mutate(z = (observed - null_mean) / null_sd, .after = null_sd)
print(as.data.frame(null_summary))

write_tsv(null_model, snakemake@output[["null_model"]], na = "")
write_tsv(null_summary, snakemake@output[["summary"]])
cat("\nDone\n")
