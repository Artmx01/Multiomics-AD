# complete_nodes.R
# The same nodes in the networks of every condition: the union of the nodes
# with at least one edge in any network. A node that is only in the other
# network is added as a "dummy": it has no edges here because SGCCA did not
# select it in this condition (ARACNe never tested it), not because the data
# say it has no relations.
# Output, one table per condition: feature, name, layer, degree, status
#   status  connected  node of this network (degree > 0)
#           dummy      node of another network only (degree 0 by construction)
# Use them with the edges of the same condition, e.g. in igraph:
#   graph_from_data_frame(edges, vertices = nodes)
# Run by Snakemake (rule complete_nodes).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
})

conditions <- unlist(snakemake@params[["conditions"]])

# The file of one condition among a set of files: ..._<condition>.tsv
file_of <- function(files, condition) {
  file <- grep(paste0("_", condition, "\\.tsv$"), files, value = TRUE)
  stopifnot(length(file) == 1)
  file
}

# Nodes of one network, with their degree (one row per feature)
network_nodes <- function(condition) {
  edges <- read_tsv(file_of(unlist(snakemake@input[["networks"]]), condition),
                    show_col_types = FALSE)
  bind_rows(
    dplyr::select(edges, feature = feature_a, name = name_a, layer = layer_a),
    dplyr::select(edges, feature = feature_b, name = name_b, layer = layer_b)
  ) |>
    count(feature, name, layer, name = "degree")
}

nodes <- setNames(map(conditions, network_nodes), conditions)

# Union of the nodes of every network; a feature has the same name and layer
# everywhere
universe <- nodes |>
  map(\(n) dplyr::select(n, feature, name, layer)) |>
  bind_rows() |>
  distinct()
stopifnot(!anyDuplicated(universe$feature))

for (condition in conditions) {
  completed <- universe |>
    left_join(dplyr::select(nodes[[condition]], feature, degree), by = "feature") |>
    mutate(
      degree = coalesce(degree, 0L),
      status = if_else(degree > 0, "connected", "dummy")
    ) |>
    arrange(match(layer, c("methyl", "rnaseq", "mirna")), feature)
  stopifnot(nrow(completed) == nrow(universe))

  write_tsv(completed, file_of(unlist(snakemake@output), condition))

  cat("\n==", condition, ":", nrow(completed), "nodes\n")
  print(count(completed, layer, status))
}

cat("\nDone\n")
