# Part 11: compare pathway enrichment results between microglia and astrocytes

Sys.setenv(SINGLE_CELL_PROJECT_DIR = getwd())
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR")
source(file.path(project_dir, "02_notebooks", "helper_functions.R"))

suppressPackageStartupMessages({ library(ggplot2) })

microglia_dir <- file.path(results_dir, "microglia")
astrocyte_dir <- file.path(results_dir, "astrocyte")
out_dir <- file.path(results_dir, "comparison")
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load and merge GSEA results across shared pathway collections
collections <- c("hallmark", "go_bp", "reactome")
read_pathways <- function(cell_type, path_dir) {
  do.call(rbind, lapply(collections, function(collection) {
    f <- file.path(path_dir, paste0("gsea_", collection, ".csv"))
    x <- read.csv(f)
    x$cell_type <- cell_type
    x$collection <- collection
    x
  }))
}

microglia <- read_pathways("microglia", microglia_dir)
astrocyte <- read_pathways("astrocyte", astrocyte_dir)
pathways <- merge(microglia, astrocyte, by = c("pathway", "collection"),
                  suffixes = c("_microglia", "_astrocyte"))

# 2. Classify significance (padj < 0.05) and NES direction agreement
pathways$significant_microglia <- !is.na(pathways$padj_microglia) & pathways$padj_microglia < 0.05
pathways$significant_astrocyte <- !is.na(pathways$padj_astrocyte) & pathways$padj_astrocyte < 0.05
pathways$microglia_only <- pathways$significant_microglia & !pathways$significant_astrocyte
pathways$astrocyte_only <- !pathways$significant_microglia & pathways$significant_astrocyte
pathways$shared_significant <- pathways$significant_microglia & pathways$significant_astrocyte
pathways$same_NES_direction <- !is.na(pathways$NES_microglia) & !is.na(pathways$NES_astrocyte) &
  sign(pathways$NES_microglia) == sign(pathways$NES_astrocyte)
pathways$opposite_NES_direction <- pathways$shared_significant & !pathways$same_NES_direction

pathways$category <- "not significant in either"
pathways$category[pathways$microglia_only] <- "microglia only"
pathways$category[pathways$astrocyte_only] <- "astrocyte only"
pathways$category[pathways$shared_significant & pathways$same_NES_direction] <- "shared same direction"
pathways$category[pathways$opposite_NES_direction] <- "shared opposite direction"

# 3. Export full, shared, and per-collection summary tables
write.csv(pathways, file.path(out_dir, "pathway_comparison.csv"), row.names = FALSE)
write.csv(pathways[pathways$shared_significant, ],
          file.path(out_dir, "pathways_shared_significant.csv"), row.names = FALSE)

summary <- aggregate(
  cbind(significant_microglia, significant_astrocyte,
        microglia_only, astrocyte_only,
        shared_significant, opposite_NES_direction) ~ collection,
  data = pathways, FUN = sum)
write.csv(summary, file.path(out_dir, "pathway_comparison_summary.csv"), row.names = FALSE)

# 4. Plot NES comparison for all pathways significant in at least one cell type
plot_data <- pathways[pathways$significant_microglia |
                        pathways$significant_astrocyte, ]

p <- ggplot(data = plot_data, aes(NES_microglia, NES_astrocyte)) +
  geom_point(aes(colour = category), alpha = 0.75, size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              colour = "grey40") +
  coord_equal() +
  facet_wrap(~collection) +
  labs(title = "Microglia and astrocyte pathway NES comparison",
       subtitle = "Pathways significant in at least one cell type",
       x = "Microglia NES",
       y = "Astrocyte NES",
       colour = NULL)

ggsave(file.path(fig_dir, "pathway_NES_comparison.png"),
       p, width = 10, height = 5, dpi = 300)

# 5. Record package versions for reproducibility
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo_compare_pathways.txt"))