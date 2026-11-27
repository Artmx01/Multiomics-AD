# table_topology.R
# Table 1 of the paper: global topology of the whole network and of the RNA
# layer (gene-gene subgraph) of every condition (rule network_topology).
# Output: one row per metric; one column per scope x condition, with the values
# already rounded as in the paper.
# Run by Snakemake (rule table_topology).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
})

conditions <- c("control", "AD")
condition_labels <- c(control = "Control", AD = "AD")
scope_labels <- c(all = "Whole network", rnaseq = "RNA layer")

# Metrics, in this order, with their name in the table and their format
fmt_int <- \(x) format(round(x), big.mark = ",", trim = TRUE)
fmt_dec <- \(digits) \(x) sub("^-(0\\.0+)$", "\\1", formatC(x, format = "f", digits = digits))
metrics <- list(
  n_nodes = list("Nodes", fmt_int),
  n_edges = list("Edges", fmt_int),
  density = list("Density", fmt_dec(3)),
  n_components = list("Connected components", fmt_int),
  degree_median = list("Median degree", fmt_int),
  degree_max = list("Maximum degree", fmt_int),
  clustering_global = list("Clustering coefficient (global)", fmt_dec(2)),
  assortativity = list("Degree assortativity", fmt_dec(2)),
  mean_distance = list("Mean shortest path", fmt_dec(1)),
  diameter = list("Diameter", fmt_int),
  kcore_max = list("Maximum k-core", fmt_int),
  n_communities = list("Leiden communities", fmt_int),
  modularity = list("Modularity", fmt_dec(2))
)

# The file of one condition among the inputs: ..._<condition>.tsv
file_of <- function(condition) {
  file <- grep(paste0("_", condition, "\\.tsv$"), unlist(snakemake@input), value = TRUE)
  stopifnot(length(file) == 1)
  file
}

global <- map(conditions, \(condition) {
  read_tsv(file_of(condition), show_col_types = FALSE) |> mutate(condition = condition)
}) |>
  list_rbind()

table1 <- global |>
  dplyr::select(scope, condition, all_of(names(metrics))) |>
  pivot_longer(all_of(names(metrics)), names_to = "metric", values_to = "value") |>
  mutate(
    text = map2_chr(metric, value, \(m, v) metrics[[m]][[2]](v)),
    column = paste(scope_labels[scope], condition_labels[condition], sep = " - "),
    column = factor(column, as.vector(outer(condition_labels, scope_labels, \(c, s) paste(s, c, sep = " - ")))),
    metric = factor(map_chr(metric, \(m) metrics[[m]][[1]]), map_chr(metrics, 1))
  ) |>
  arrange(column) |>
  dplyr::select(Metric = metric, column, text) |>
  pivot_wider(names_from = column, values_from = text) |>
  arrange(Metric)

print(as.data.frame(table1))
write_tsv(table1, snakemake@output[[1]])
cat("\nDone\n")
