# Part 9: pathway enrichment for astrocyte DE results

Sys.setenv(SINGLE_CELL_PROJECT_DIR = getwd())
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR")
source(file.path(project_dir, "02_notebooks", "helper_functions.R"))

suppressPackageStartupMessages({ library(fgsea); library(clusterProfiler)
  library(org.Hs.eg.db); library(ggplot2) })
set.seed(2026)

out_dir <- file.path(results_dir, "astrocyte"); fig_dir <- file.path(out_dir, "figures")
tab <- read.csv(file.path(out_dir, "DE_main.csv"))

ranks <- make_ranks(tab)

# 1. GSEA on all tested genes
collections <- list(
  hallmark = get_gene_sets("H"),
  go_bp    = get_gene_sets("C5", "GO:BP"),
  reactome = get_gene_sets("C2", "CP:REACTOME"),
  custom   = list(
    reactive_astrocyte     = c("CD44", "SERPINA3", "C3", "CHI3L1", "CRYAB", "MAOB", "TNC", "GFAP", "VIM"),
    homeostatic_astrocyte  = c("AQP4", "SLC1A2", "SLC1A3", "ALDH1L1", "GJA1", "KCNJ10", "GLUL", "GPC5", "SLC4A4"),
    stress_proteostasis    = c("CRYAB", "HSPB1", "HSPA1A", "HSPA1B", "HSPB8", "FOS", "JUN", "SOD2", "MT2A"),
    lipid_abeta_metabolism = c("APOE", "CLU", "LRP1", "APOD", "CST3", "MT3", "IDE", "MME", "CYP46A1")))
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
  labs(title = "Astrocyte pathways, AD vs control (GSEA)", y = NULL, colour = "-log10 FDR")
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
