# combine_layers.R
# Stacks the 3 SGCCA tables of one condition (methyl, rnaseq, mirna) into one
# matrix, the input of ARACNe-AP: tab-separated, first column 'gene' (feature
# ID: CpG, gene or miRNA), one column per sample, same samples in every layer.
# Also writes the layer of every feature (feature, layer).
# Run by Snakemake (rule combine_layers).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
})

# One table per layer, in the order of config.yaml (layers)
blocks <- map(snakemake@input[["blocks"]], \(file) read_tsv(file, show_col_types = FALSE))
names(blocks) <- unlist(snakemake@params[["layers"]])

# ARACNe-AP needs the same samples in every row
samples <- setdiff(colnames(blocks[[1]]), "gene")
walk(blocks, \(block) stopifnot(setequal(setdiff(colnames(block), "gene"), samples)))

# Same column order in every layer, then one layer below the other
matrix <- blocks |>
  map(\(block) select(block, gene, all_of(samples))) |>
  bind_rows()

# ARACNe-AP needs unique IDs and no missing values
stopifnot(!anyDuplicated(matrix$gene), !anyNA(matrix))

feature_layers <- blocks |>
  imap(\(block, layer) tibble(feature = block$gene, layer = layer)) |>
  bind_rows()

write_tsv(matrix, snakemake@output[["matrix"]])
write_tsv(feature_layers, snakemake@output[["layers"]])

print(count(feature_layers, layer))
cat(nrow(matrix), "features x", length(samples), "samples\n")
cat("\nDone\n")
