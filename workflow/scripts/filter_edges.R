# filter_edges.R
# Multilayer network of one condition from the ARACNe-AP network:
#   1. One row per pair of features: with all features as regulators, ARACNe
#      can report A->B and B->A, and both are the same edge.
#   2. Layer of both ends and type of the edge (e.g. methyl-rnaseq). The two
#      layers of a type are in the order of config.yaml (layers).
#   3. Removes the edges with both ends in a layer of edge_filter in
#      config.yaml (methyl: no CpG-CpG edges).
# Output: the network (feature_a, feature_b, layer_a, layer_b, edge_type, MI,
# pvalue) and the number of edges of each type before and after the filter.
# Run by Snakemake (rule filter_edges).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

layer_order <- unlist(snakemake@params[["layers"]])
remove_within <- unlist(snakemake@params[["remove_within_layer"]])

feature_layers <- read_tsv(snakemake@input[["layers"]], show_col_types = FALSE)
layer_of <- setNames(feature_layers$layer, feature_layers$feature)

edges <- read_tsv(
  snakemake@input[["network"]],
  col_types = cols(Regulator = "c", Target = "c", MI = "d", pvalue = "d")
)
stopifnot(all(c(edges$Regulator, edges$Target) %in% names(layer_of)))

network <- edges |>
  # Each end with its layer; the end of the first layer (config.yaml order) is
  # 'a', and within one layer the ID that sorts first
  mutate(
    layer_r = layer_of[Regulator],
    layer_t = layer_of[Target],
    rank_r = match(layer_r, layer_order),
    rank_t = match(layer_t, layer_order),
    r_first = rank_r < rank_t | (rank_r == rank_t & Regulator < Target),
    feature_a = if_else(r_first, Regulator, Target),
    feature_b = if_else(r_first, Target, Regulator),
    layer_a = if_else(r_first, layer_r, layer_t),
    layer_b = if_else(r_first, layer_t, layer_r),
    edge_type = paste(layer_a, layer_b, sep = "-")
  ) |>
  # A->B and B->A: keep the row with the lowest p-value
  arrange(pvalue) |>
  distinct(feature_a, feature_b, .keep_all = TRUE) |>
  select(feature_a, feature_b, layer_a, layer_b, edge_type, MI, pvalue)

filtered <- network |>
  filter(!(layer_a == layer_b & layer_a %in% remove_within))

edge_types <- count(network, edge_type, name = "edges_aracne") |>
  left_join(count(filtered, edge_type, name = "edges_kept"), by = "edge_type") |>
  mutate(edges_kept = coalesce(edges_kept, 0L))

write_tsv(filtered, snakemake@output[["network"]])
write_tsv(edge_types, snakemake@output[["edge_types"]])

cat(nrow(edges), "rows in the ARACNe-AP network,", nrow(network), "unique edges\n")
print(edge_types)
cat("\nDone\n")
