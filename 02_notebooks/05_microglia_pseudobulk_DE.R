# Part 5: donor-level pseudobulk differential expression in microglia

Sys.setenv(SINGLE_CELL_PROJECT_DIR = path.expand("~/Desktop/AIDA/scRNA Transcriptomics/Project"))
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR")
source(file.path(project_dir, "02_notebooks", "helper_functions.R"))

suppressPackageStartupMessages({ library(edgeR); library(ggplot2); library(ggrepel); library(pheatmap) })
out_dir <- file.path(results_dir, "microglia"); fig_dir <- file.path(out_dir, "figures")

inputs <- read_inputs()

# 1. Aggregate raw counts per donor 
excluded <- readRDS(file.path(out_dir, "excluded_microglia_ids.rds"))
keep_ids <- setdiff(inputs$meta$nucleus_id[inputs$meta$cell_type == "microglial cell"], excluded)
cat("Excluded", length(excluded), "nuclei; pseudobulk uses", length(keep_ids), "microglial nuclei\n")
stopifnot(length(excluded) > 0)   # catches an empty exclusion file
pb <- aggregate_pseudobulk(inputs, "microglial cell", keep_ids)
saveRDS(pb, file.path(out_dir, "microglia_pseudobulk.rds"))

# 2. Main model
# Age is modelled as bands because unspecified 80+ ages have no exact value
main <- run_edger(pb, inputs$selected, inputs$genes, min_nuclei = 30,
                  design_formula = ~ group + sex + age_band)
write.csv(main$table, file.path(out_dir, "DE_main.csv"), row.names = FALSE)
write.csv(main$samples[, c("donor_id", "group", "sex", "age_band", "n_nuclei")],
          file.path(out_dir, "donors_included.csv"), row.names = FALSE)
print(table(main$samples$group)); print(sum(main$table$FDR < 0.05))

# 3. Diagnostics
mds <- plotMDS(main$y, plot = FALSE)
p_mds <- ggplot(data.frame(main$samples, dim1 = mds$x, dim2 = mds$y),
                aes(dim1, dim2, colour = group, shape = sex)) + geom_point(size = 2.5) +
  labs(title = "Microglia pseudobulk samples (MDS)", x = "Dimension 1", y = "Dimension 2")
ggsave(file.path(fig_dir, "pseudobulk_mds.png"), p_mds, width = 7, height = 5)

p_hist <- ggplot(main$table, aes(PValue)) + geom_histogram(bins = 40, boundary = 0) +
  labs(title = "P-value distribution, AD vs control")
ggsave(file.path(fig_dir, "pvalue_histogram.png"), p_hist, width = 6, height = 4)

# Positive control: sex genes should be strongly significant for the sex term
sex_coef <- grep("^sex", colnames(main$design), value = TRUE)
sex_top <- topTags(glmQLFTest(main$fit, coef = sex_coef), n = 15)$table
write.csv(sex_top, file.path(out_dir, "sex_positive_control.csv"), row.names = FALSE)

# 4. Figures 
known <- c("APOE", "TREM2", "SPP1", "GPNMB", "CD74", "TYROBP", "PLCG2", "ABI3",
           "INPP5D", "MS4A6A", "BIN1", "SPI1", "P2RY12", "CX3CR1")
tab <- main$table
tab$label <- ifelse(rank(tab$PValue) <= 15 | (tab$gene_name %in% known & tab$FDR < 0.05),
                    tab$gene_name, NA)
p_volcano <- ggplot(tab, aes(logFC, -log10(PValue), colour = FDR < 0.05)) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_text_repel(aes(label = label), colour = "black", size = 3, na.rm = TRUE, max.overlaps = 30) +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#159AA0")) +
  labs(title = "Microglia: AD vs control", x = "log2 fold change", colour = "FDR < 0.05")
ggsave(file.path(fig_dir, "volcano.png"), p_volcano, width = 8, height = 6)

top_ids <- head(tab$gene_id[order(tab$PValue)], 40)
logcpm <- cpm(main$y, log = TRUE)[match(top_ids, main$y$genes$gene_id), ]
rownames(logcpm) <- tab$gene_name[match(top_ids, tab$gene_id)]
ord <- order(main$samples$group)
pheatmap(logcpm[, ord], scale = "row", cluster_cols = FALSE, show_colnames = FALSE,
         annotation_col = main$samples[ord, c("group", "sex", "age_band")],
         filename = file.path(fig_dir, "top_genes_heatmap.png"), width = 9, height = 9)

# 5. Sensitivity analyses
exact_age_donors <- inputs$selected$donor_id[!inputs$selected$age_80plus_unspecified]
sens <- list(
  min_nuclei_50 = run_edger(pb, inputs$selected, inputs$genes, min_nuclei = 50),
  no_age        = run_edger(pb, inputs$selected, inputs$genes, design_formula = ~ group + sex),
  exact_age     = run_edger(pb, inputs$selected, inputs$genes, donors = exact_age_donors,
                            design_formula = ~ group + sex + scale(age_exact)),
  no_exclusion  = run_edger(aggregate_pseudobulk(inputs, "microglial cell"),
                            inputs$selected, inputs$genes))
compare <- function(a, b) {
  g <- intersect(a$gene_id, b$gene_id)
  sig_a <- a$gene_id[a$FDR < 0.05]; sig_b <- b$gene_id[b$FDR < 0.05]
  c(logFC_correlation = cor(a$logFC[match(g, a$gene_id)], b$logFC[match(g, b$gene_id)]),
    n_sig_main = length(sig_a), n_sig_alt = length(sig_b),
    overlap = length(intersect(sig_a, sig_b)))
}
sens_summary <- data.frame(analysis = names(sens),
                           n_donors = sapply(sens, function(s) nrow(s$samples)),
                           t(sapply(sens, function(s) compare(main$table, s$table))))
write.csv(sens_summary, file.path(out_dir, "sensitivity_summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo_DE.txt"))