# gene_symbols.R
# Gene symbol of every gene (Ensembl ID) of the networks, from org.Hs.eg.db
# (offline). Genes without a symbol keep NA; plots then show the Ensembl ID.
# Output: ensembl, symbol.
# Run by Snakemake (rule gene_symbols).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
})
# AnnotationDbi is used with :: only, so it does not mask dplyr::select()

# Genes (layer rnaseq) of every network
genes <- snakemake@input[["networks"]] |>
  map(\(file) read_tsv(file, show_col_types = FALSE)) |>
  map(\(net) c(net$feature_a[net$layer_a == "rnaseq"], net$feature_b[net$layer_b == "rnaseq"])) |>
  unlist() |>
  unique() |>
  sort()

symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = genes, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"
)

table <- tibble(ensembl = genes, symbol = unname(symbols))
write_tsv(table, snakemake@output[[1]])

cat(nrow(table), "genes,", sum(is.na(table$symbol)), "without symbol\n")
cat("\nDone\n")
