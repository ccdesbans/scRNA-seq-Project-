# Part 12: select and plot the top AD pathways in microglia and astrocytes

library(ggplot2)
fig_dir <- "04_results/comparison/figures"

# Load pathway comparison results
pathways <- read.csv("04_results/comparison/pathway_comparison.csv")

# Keep pathways significant in at least one cell type
sig <- pathways[pathways$significant_microglia | pathways$significant_astrocyte, ]

# Sort by collection and lowest adjusted p-value
sig$best_padj <- pmin(sig$padj_microglia, sig$padj_astrocyte, na.rm = TRUE)
sig <- sig[order(sig$collection, sig$best_padj), ]

# Take the top 5 pathways per collection
top <- data.frame()
for (col in unique(sig$collection)) {
  top <- rbind(top, head(sig[sig$collection == col, ], 5))
}
write.csv(top, "04_results/comparison/top_pathways.csv", row.names = FALSE)

# Clean pathway names and combine microglia and astrocyte values for plotting
top$name <- sub("^(HALLMARK|GOBP|REACTOME)_", "", top$pathway)
mg <- data.frame(pathway = top$name, collection = top$collection, cell_type = "Microglia", NES = top$NES_microglia, significant = top$significant_microglia)
ast <- data.frame(pathway = top$name, collection = top$collection, cell_type = "Astrocyte", NES = top$NES_astrocyte, significant = top$significant_astrocyte)
plot_df <- rbind(mg, ast)
plot_df <- plot_df[!is.na(plot_df$NES), ]

# Plot NES values side by side for microglia and astrocytes
p <- ggplot(plot_df, aes(NES, reorder(pathway, NES), colour = cell_type, shape = significant)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_grid(collection ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Top AD pathways in microglia vs astrocytes", x = "NES", y = NULL, colour = "Cell type", shape = "FDR < 0.05") +
  theme_minimal()

# Save figure and package versions
ggsave("04_results/comparison/figures/top_pathways_comparison.png", p, width = 11, height = 8, dpi = 300)

# Clean pathway names for plotting

pathways$pathway_label <- sub("^(HALLMARK_|GOBP_|REACTOME_)", "", pathways$pathway)
pathways$pathway_label <- gsub("_", " ", pathways$pathway_label)

# 5. Plot top shared pathways (up to 5 per collection)

shared <- pathways[pathways$category == "shared same direction", ]
shared$best_padj <- pmin(shared$padj_microglia, shared$padj_astrocyte, na.rm = TRUE)
shared_top <- data.frame()

for (col in unique(shared$collection)) {
  x <- shared[shared$collection == col, ]
  shared_top <- rbind(shared_top, head(x[order(x$best_padj), ], 5))
}

if (nrow(shared_top) == 0) stop("No shared significant pathways found.")

shared_mg <- data.frame(pathway = shared_top$pathway_label, collection = shared_top$collection, cell_type = "Microglia", NES = shared_top$NES_microglia)
shared_ast <- data.frame(pathway = shared_top$pathway_label, collection = shared_top$collection, cell_type = "Astrocyte", NES = shared_top$NES_astrocyte)
shared_plot <- rbind(shared_mg, shared_ast)

p_shared <- ggplot(shared_plot, aes(x = cell_type, y = reorder(pathway, NES), fill = NES)) +
  geom_tile(colour = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  facet_grid(collection ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Shared AD-associated pathways", subtitle = "Significant in both cell types with the same NES direction", x = NULL, y = NULL, fill = "NES") +
  theme_minimal()

ggsave(file.path(fig_dir, "shared_pathways_heatmap.png"), p_shared, width = 11, height = 8, dpi = 300)

# 6. Plot top cell-type-specific pathways (up to 5 per cell type and collection)

specific <- pathways[pathways$category %in% c("microglia only", "astrocyte only"), ]
specific$best_padj <- pmin(specific$padj_microglia, specific$padj_astrocyte, na.rm = TRUE)
specific_top <- data.frame()

for (col in unique(specific$collection)) {
  for (cat in c("microglia only", "astrocyte only")) {
    x <- specific[specific$collection == col & specific$category == cat, ]
    specific_top <- rbind(specific_top, head(x[order(x$best_padj), ], 5))
  }
}

if (nrow(specific_top) == 0) stop("No cell-type-specific pathways found.")

specific_top$cell_type <- ifelse(specific_top$category == "microglia only", "Microglia", "Astrocyte")
specific_top$NES <- ifelse(specific_top$cell_type == "Microglia", specific_top$NES_microglia, specific_top$NES_astrocyte)
specific_top$padj <- ifelse(specific_top$cell_type == "Microglia", specific_top$padj_microglia, specific_top$padj_astrocyte)

p_specific <- ggplot(specific_top, aes(x = cell_type, y = reorder(pathway_label, NES), size = -log10(padj), colour = NES)) +
  geom_point() +
  scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  facet_grid(collection ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Cell-type-specific AD-associated pathways", subtitle = "Top pathways significant in only one cell type", x = NULL, y = NULL, size = "-log10 padj", colour = "NES") +
  theme_minimal()

ggsave(file.path(fig_dir, "cell_type_specific_pathways.png"), p_specific, width = 12, height = 10, dpi = 300)

capture.output(sessionInfo(), file = "04_results/comparison/sessionInfo_top_pathways.txt")