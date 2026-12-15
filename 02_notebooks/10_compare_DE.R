# Part 10: compare donor-level differential expression results between microglia and astrocytes

Sys.setenv(SINGLE_CELL_PROJECT_DIR = getwd())
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR")
source(file.path(project_dir, "02_notebooks", "helper_functions.R"))

suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })
set.seed(2026)

microglia_dir <- file.path(results_dir, "microglia")
astrocyte_dir <- file.path(results_dir, "astrocyte")
out_dir <- file.path(results_dir, "comparison")
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load and merge microglia and astrocyte pseudobulk DE tables
microglia <- read.csv(file.path(microglia_dir, "DE_main.csv"))
astrocyte <- read.csv(file.path(astrocyte_dir, "DE_main.csv"))

microglia <- microglia[, c("gene_id", "gene_name", "logFC", "PValue", "FDR")]
astrocyte <- astrocyte[, c("gene_id", "gene_name", "logFC", "PValue", "FDR")]
names(microglia)[3:5] <- c("logFC_microglia", "PValue_microglia", "FDR_microglia")
names(astrocyte)[3:5] <- c("logFC_astrocyte", "PValue_astrocyte", "FDR_astrocyte")

comparison <- merge(microglia, astrocyte, by = c("gene_id", "gene_name"), all = TRUE)

# 2. Classify significance (FDR < 0.05) and direction of change
comparison$significant_microglia <- !is.na(comparison$FDR_microglia) & comparison$FDR_microglia < 0.05
comparison$significant_astrocyte <- !is.na(comparison$FDR_astrocyte) & comparison$FDR_astrocyte < 0.05
comparison$direction_microglia <- ifelse(is.na(comparison$logFC_microglia), NA,
                                         ifelse(comparison$logFC_microglia > 0, "up",
                                                ifelse(comparison$logFC_microglia < 0, "down", "none")))
comparison$direction_astrocyte <- ifelse(is.na(comparison$logFC_astrocyte), NA,
                                         ifelse(comparison$logFC_astrocyte > 0, "up",
                                                ifelse(comparison$logFC_astrocyte < 0, "down", "none")))
comparison$shared_significant <- comparison$significant_microglia & comparison$significant_astrocyte
comparison$same_direction <- !is.na(comparison$direction_microglia) &
  !is.na(comparison$direction_astrocyte) &
  comparison$direction_microglia == comparison$direction_astrocyte
comparison$opposite_direction <- comparison$shared_significant & !comparison$same_direction

comparison$category <- "not significant in either"
comparison$category[comparison$significant_microglia & !comparison$significant_astrocyte] <- "microglia only"
comparison$category[!comparison$significant_microglia & comparison$significant_astrocyte] <- "astrocyte only"
comparison$category[comparison$shared_significant & comparison$same_direction] <- "shared same direction"
comparison$category[comparison$opposite_direction] <- "shared opposite direction"

# 3. Export full, shared, and summary DE comparison tables
write.csv(comparison, file.path(out_dir, "DE_gene_comparison.csv"), row.names = FALSE)
write.csv(comparison[comparison$shared_significant, ],
          file.path(out_dir, "DE_shared_significant.csv"), row.names = FALSE)

tested <- complete.cases(comparison$logFC_microglia, comparison$logFC_astrocyte)
summary <- data.frame(
  n_genes_total = nrow(comparison),
  n_genes_compared = sum(tested),
  n_significant_microglia = sum(comparison$significant_microglia),
  n_significant_astrocyte = sum(comparison$significant_astrocyte),
  n_microglia_only = sum(comparison$category == "microglia only"),
  n_astrocyte_only = sum(comparison$category == "astrocyte only"),
  n_shared_significant = sum(comparison$shared_significant),
  n_shared_same_direction = sum(comparison$shared_significant & comparison$same_direction),
  n_shared_opposite_direction = sum(comparison$opposite_direction),
  logFC_correlation = cor(comparison$logFC_microglia[tested], comparison$logFC_astrocyte[tested]))
write.csv(summary, file.path(out_dir, "DE_comparison_summary.csv"), row.names = FALSE)

# 4. Plot microglia vs. astrocyte log2 fold changes
plot_data <- comparison[tested, ]

nonsig <- plot_data[plot_data$category == "not significant in either", ]
sig <- plot_data[plot_data$category != "not significant in either", ]

r_value <- summary$logFC_correlation

p <- ggplot(data = nonsig, aes(logFC_microglia, logFC_astrocyte)) +
  geom_point(colour = "grey85", alpha = 0.45, size = 0.8) +
  geom_point(data = sig, aes(colour = category), alpha = 0.7, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey40") +
  coord_equal() +
  labs(title = "Microglia and astrocyte DE comparison",
       subtitle = paste0("Pearson r = ", round(r_value, 3),
                         "; R² = ", round(r_value^2, 3),
                         "; n = ", nrow(plot_data), " genes"),
       x = "Microglia log2 fold change",
       y = "Astrocyte log2 fold change",
       colour = NULL)

plot_labels <- sig[
  sig$shared_significant &
    !is.na(sig$gene_name) &
    sig$gene_name != "" &
    !grepl("^ENSG", sig$gene_name),]

if (nrow(plot_labels) > 0) {
  plot_labels$label_score <- pmin(plot_labels$FDR_microglia,
                                  plot_labels$FDR_astrocyte)
  plot_labels <- plot_labels[order(plot_labels$label_score), ]
  plot_labels <- head(plot_labels, 10)
  
  p <- p + geom_text_repel(data = plot_labels,
                           aes(logFC_microglia, logFC_astrocyte,
                               label = gene_name),
                           size = 3, max.overlaps = 20)}

ggsave(file.path(fig_dir, "DE_logFC_comparison.png"),
       p, width = 8, height = 6, dpi = 300)
# 5. Record package versions for reproducibility
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo_compare_DE.txt"))