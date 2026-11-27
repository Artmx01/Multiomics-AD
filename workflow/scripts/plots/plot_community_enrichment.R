# plot_community_enrichment.R
# Exploration figure (not a figure of the paper): GO BP terms enriched in the
# genes (RNA layer) of each Leiden community (rule community_enrichment). The
# top_terms most significant terms of every community; one plot per condition
# (communities of different conditions are different), stacked, each with its
# own x axis: community, with the number of genes tested under it.
# Output: results/plots/communities/communityEnrichment.pdf and .png.
# Run by Snakemake (rule plot_community_enrichment).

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
source(snakemake@input[["topology_panels"]]) # read_conditions()

conditions <- unlist(snakemake@params[["conditions"]])
top_terms <- snakemake@params[["top_terms"]]

enrichment <- read_conditions(snakemake@input[["enrichment"]], conditions) |>
  mutate(
    community = as.integer(as.character(Cluster)),
    gene_ratio = as.numeric(sub("/.*", "", GeneRatio)) / as.numeric(sub(".*/", "", GeneRatio)),
    # Genes of the community that were tested (with an Entrez ID)
    n_genes = as.integer(sub(".*/", "", GeneRatio))
  )
cat("Enriched terms per condition and community:\n")
print(as.data.frame(count(enrichment, condition, community)))

if (nrow(enrichment) == 0) {
  figure <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No GO BP term enriched in any community",
             size = PUB_LABEL_SIZE, family = PUB_FONT, colour = INK_SECONDARY) +
    theme_void()
  n_terms <- 4
} else {
  shown <- enrichment |>
    group_by(condition, community) |>
    slice_min(p.adjust, n = top_terms, with_ties = FALSE) |>
    ungroup() |>
    distinct(condition, Description)

  terms <- enrichment |>
    semi_join(shown, by = c("condition", "Description")) |>
    mutate(
      label = shorten(Description, 55),
      x = paste0(community, "\n(", n_genes, ")")
    )
  n_terms <- nrow(distinct(terms, condition, label))

  # Same size and colour scales in both plots, so that the legends can be merged
  size_limits <- range(-log10(terms$p.adjust))
  ratio_limits <- range(terms$gene_ratio)

  condition_plot <- function(cond) {
    d <- terms |>
      filter(condition == cond) |>
      group_by(label) |>
      mutate(first = min(community)) |>
      ungroup() |>
      # Terms ordered by their first community, top to bottom
      arrange(desc(first), label) |>
      mutate(
        label = factor(label, unique(label)),
        x = factor(x, unique(x[order(community)]))
      )
    ggplot(d, aes(x, label)) +
      geom_point(aes(size = -log10(p.adjust), colour = gene_ratio)) +
      scale_size_continuous(name = "-log10(padj)", range = c(1, 3.5), limits = size_limits) +
      scale_colour_gradient(name = "Gene ratio", low = "grey80", high = INK, n.breaks = 3,
                            limits = ratio_limits,
                            guide = guide_colourbar(barheight = unit(15, "mm"))) +
      labs(x = "Leiden community (genes tested)", y = NULL, title = CONDITION_LABELS[[cond]]) +
      theme_pub() +
      theme(legend.position = "right",
            panel.grid.major = element_line(colour = "grey92", linewidth = 0.2))
  }

  shown_conditions <- intersect(CONDITION_ORDER, unique(as.character(terms$condition)))
  plots <- map(shown_conditions, condition_plot)
  terms_per_condition <- map_int(shown_conditions, \(cond) n_distinct(terms$label[terms$condition == cond]))
  figure <- wrap_plots(plots, ncol = 1, heights = terms_per_condition, guides = "collect") +
    plot_annotation(title = "GO BP terms enriched in the genes of each Leiden community",
                    theme = theme(plot.title = element_text(size = PUB_TITLE_SIZE, face = "bold")))
}
cat("Terms shown:", n_terms, "\n")

height <- min(45 + 3.2 * n_terms, FIG_MAX_HEIGHT)
ggsave(snakemake@output[["pdf"]], figure, width = FIG_WIDTH[["double"]], height = height,
       units = "mm", device = cairo_pdf)
ggsave(snakemake@output[["png"]], figure, width = FIG_WIDTH[["double"]], height = height,
       units = "mm", dpi = 300)

cat("Figure:", FIG_WIDTH[["double"]], "x", height, "mm\nDone\n")
