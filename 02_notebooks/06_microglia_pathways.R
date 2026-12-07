# Part 6: pathway enrichment for microglia DE results

Sys.setenv(SINGLE_CELL_PROJECT_DIR = path.expand("~/Desktop/AIDA/scRNA Transcriptomics/Project"))
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR")
source(file.path(project_dir, "02_notebooks", "helper_functions.R"))

suppressPackageStartupMessages({ library(fgsea); library(clusterProfiler)
  library(org.Hs.eg.db); library(ggplot2) })
set.seed(2026)

out_dir <- file.path(results_dir, "microglia"); fig_dir <- file.path(out_dir, "figures")
tab <- read.csv(file.path(out_dir, "DE_main.csv"))

ranks <- make_ranks(tab)

# 1. GSEA on all tested genes
collections <- list(
  hallmark = get_gene_sets("H"),
  go_bp    = get_gene_sets("C5", "GO:BP"),
  reactome = get_gene_sets("C2", "CP:REACTOME"),
  custom   = list(
    DAM_like     = c("APOE", "SPP1", "GPNMB", "TREM2", "CD74", "TYROBP", "LPL", "CST7", "ITGAX"),
    homeostatic  = c("P2RY12", "CX3CR1", "TMEM119", "CSF1R", "SELPLG", "P2RY13", "GPR34"),
    interferon   = c("IFITM3", "ISG15", "IFI6", "MX1", "IFIT1", "IFIT3", "STAT1", "IRF7"),
    AD_GWAS_mg   = c("TREM2", "PLCG2", "ABI3", "INPP5D", "MS4A6A", "MS4A4A", "BIN1", "SPI1", "CD33")))
gsea <- lapply(names(collections), function(n) {
  g <- as.data.frame(fgsea(collections[[n]], ranks, minSize = if (n == "custom") 5 else 15,
                           maxSize = 500))
  g$leadingEdge <- vapply(g$leadingEdge, paste, character(1), collapse = ";")
  g$collection <- n
  write.csv(g[order(g$padj), ], file.path(out_dir, paste0("gsea_", n, ".csv")), row.names = FALSE)
  g
})
names(gsea) <- names(collections)

top <- do.call(rbind, lapply(gsea[c("hallmark", "go_bp", "reactome")], function(g)
  head(g[order(g$padj), ], 10)))
top$pathway <- sub("^(HALLMARK|GOBP|REACTOME)_", "", top$pathway)
p_gsea <- ggplot(top, aes(NES, reorder(pathway, NES), size = size, colour = -log10(padj))) +
  geom_point() + geom_vline(xintercept = 0, linetype = "dashed") +
  facet_grid(collection ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Microglia pathways, AD vs control (GSEA)", y = NULL, colour = "-log10 FDR")
ggsave(file.path(fig_dir, "gsea_top_pathways.png"), p_gsea, width = 11, height = 10)

# 2. Over-representation of significant genes (complementary) 
universe <- names(ranks)
for (direction in c("up", "down")) {
  sig <- tab$gene_name[tab$FDR < 0.05 & (if (direction == "up") tab$logFC > 0 else tab$logFC < 0)]
  if (length(sig) >= 10) {
    ora <- enrichGO(sig, universe = universe, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP")
    write.csv(as.data.frame(ora), file.path(out_dir, paste0("ora_go_bp_", direction, ".csv")),
              row.names = FALSE)
  }
}
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo_pathways.txt"))