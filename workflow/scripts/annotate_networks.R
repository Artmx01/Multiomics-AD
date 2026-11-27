# annotate_networks.R
# The network of one condition with a readable name for both ends of every
# edge: gene symbol for genes (Ensembl ID if it has none), the ID itself for
# CpGs and miRNAs. The original IDs are kept, so tables can still be joined by
# them. Columns: feature_a, feature_b, name_a, name_b, layer_a, layer_b,
# edge_type, MI, pvalue. Used by every analysis after the networks.
# Run by Snakemake (rule annotate_networks).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

network <- read_tsv(snakemake@input[["network"]], show_col_types = FALSE)
symbols <- read_tsv(snakemake@input[["symbols"]], show_col_types = FALSE)
symbol_of <- setNames(symbols$symbol, symbols$ensembl)

# Symbol for genes, the ID for everything else (and for genes without symbol)
name_of <- function(feature, layer) {
  if_else(layer == "rnaseq", coalesce(unname(symbol_of[feature]), feature), feature)
}

annotated <- network |>
  mutate(
    name_a = name_of(feature_a, layer_a),
    name_b = name_of(feature_b, layer_b),
    .after = feature_b
  )
stopifnot(nrow(annotated) == nrow(network), !anyNA(annotated$name_a), !anyNA(annotated$name_b))

write_tsv(annotated, snakemake@output[[1]])

genes <- unique(c(annotated$feature_a[annotated$layer_a == "rnaseq"],
                  annotated$feature_b[annotated$layer_b == "rnaseq"]))
cat(nrow(annotated), "edges;", length(genes), "genes,",
    sum(is.na(symbol_of[genes])), "kept their Ensembl ID (no symbol)\n")
cat("\nDone\n")
