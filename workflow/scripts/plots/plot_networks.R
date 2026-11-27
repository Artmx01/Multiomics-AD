# plot_networks.R
# The multilayer network of every condition, side by side, as a figure of its
# own (bigger than panel a of Figure 1, to explore the networks). The drawing
# is in network_drawing.R, shared with Figure 1.
# Output: results/plots/networks/networks.pdf and .png.
# Run by Snakemake (rule plot_networks).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

source(snakemake@input[["theme"]])
source(snakemake@input[["network_drawing"]])

files <- files_by_condition(unlist(snakemake@input[["networks"]]),
                            unlist(snakemake@params[["conditions"]]))
figure <- networks_plot(files, snakemake@params[["top_genes"]], snakemake@params[["seed"]])

width <- FIG_WIDTH[["double"]]
height <- 115
ggsave(snakemake@output[["pdf"]], figure, width = width, height = height, units = "mm",
       device = cairo_pdf)
ggsave(snakemake@output[["png"]], figure, width = width, height = height, units = "mm",
       dpi = FIG_DPI, bg = "white")

cat("\nDone\n")
