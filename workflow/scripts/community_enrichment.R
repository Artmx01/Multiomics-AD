# community_enrichment.R
# GO BP over-representation of the genes (RNA layer) of every Leiden community
# of the network of one condition (nodeMetrics, rule network_topology), with
# clusterProfiler::compareCluster (one cluster per community). Only the
# communities with at least min_genes genes with an Entrez ID. CpGs and miRNAs
# are not used: mapping CpGs to genes brings the bias of the 450k array.
# Background: every gene annotated in GO (clusterProfiler default).
# Output: as.data.frame() of the result (Cluster = community); an empty table
# with the same columns if no term is enriched.
# Run by Snakemake (rule community_enrichment).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

min_genes <- snakemake@params[["min_genes"]]
pvalue <- snakemake@params[["pvalue"]]

genes <- read_tsv(snakemake@input[[1]], show_col_types = FALSE) |>
  filter(status == "connected", layer == "rnaseq") |>
  mutate(entrez = AnnotationDbi::mapIds(org.Hs.eg.db, keys = feature, keytype = "ENSEMBL",
                                        column = "ENTREZID", multiVals = "first")) |>
  filter(!is.na(entrez))

sizes <- count(genes, community, name = "n_genes")
print(as.data.frame(sizes))

clusters <- genes |>
  semi_join(filter(sizes, n_genes >= min_genes), by = "community") |>
  arrange(community) |>
  (\(g) split(g$entrez, g$community))()
cat("\nCommunities with >=", min_genes, "genes:", paste(names(clusters), collapse = ", "), "\n")

empty <- tibble(Cluster = character(), ID = character(), Description = character(),
                GeneRatio = character(), BgRatio = character(), pvalue = numeric(),
                p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer())

result <- if (length(clusters) == 0) {
  NULL
} else {
  tryCatch(
    compareCluster(
      geneClusters = clusters,
      fun = "enrichGO",
      OrgDb = org.Hs.eg.db,
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = pvalue,
      readable = TRUE
    ),
    # compareCluster stops when no cluster has an enriched term
    error = \(e) {
      message("No enrichment: ", conditionMessage(e))
      NULL
    }
  )
}

table_out <- if (is.null(result)) empty else as_tibble(as.data.frame(result))
cat("\nEnriched terms per community:\n")
print(count(table_out, Cluster))

write_tsv(table_out, snakemake@output[[1]])
cat("\nDone\n")
