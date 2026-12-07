# Microglia and astrocytes in Alzheimer's disease
# Part 3: Seurat processing for exploration, normalisation, variable genes, PCA, and technical effects 
# Uses a per-donor subsample; the DE later uses all nuclei.

Sys.setenv(SINGLE_CELL_PROJECT_DIR = path.expand("~/Desktop/AIDA/scRNA Transcriptomics/Project"))
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR")
source(file.path(project_dir, "02_notebooks", "helper_functions.R"))

suppressPackageStartupMessages({ library(Seurat); library(harmony); library(ggplot2) })
set.seed(2026)

out_dir <- file.path(results_dir, "seurat_processing")
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

max_per_donor <- 100L  
n_pcs <- 15L           # changed from 30 to 15 for best dimensional reduction

# 1. Build the exploration object
inputs <- read_inputs()
ids <- sample_nuclei(inputs$meta, c("microglial cell", "astrocyte"), max_per_donor)
obj <- make_seurat(load_counts(inputs, ids), inputs$genes)
obj$log10_counts <- log10(obj$n_counts_X)

# 2. Normalisation, HVGs and PCA 
# Log-normalised values are for PCA, clustering and plots only- DE uses raw counts
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000)
sex_genes <- c("XIST", "TSIX", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY")
hvg <- VariableFeatures(obj)
hvg <- hvg[!grepl("^MT-|^RP[SL]", hvg) & !hvg %in% sex_genes]
VariableFeatures(obj) <- hvg
obj <- ScaleData(obj, features = hvg)
obj <- RunPCA(obj, features = hvg, npcs = 50, verbose = FALSE)
ggsave(file.path(fig_dir, "elbow_plot.png"), ElbowPlot(obj, ndims = 50), width = 7, height = 4)
obj <- RunUMAP(obj, reduction = "pca", dims = 1:n_pcs, reduction.name = "umap_pca")

# 3. Technical effects
covs <- intersect(c("cell_type", "donor_id", "group", "sex", "age_band",
                    "log10_counts", "percent_mt_X", "pool", "batch"), names(obj[[]]))
r2 <- pc_covariate_r2(obj, covs, "pca", n_pcs, "PCA, both cell types")

# Within one cell type, technical effects are not hidden by cell identity
for (ct in c("microglial cell", "astrocyte")) {
  sub <- obj[, obj$cell_type == ct]
  sub <- FindVariableFeatures(sub, nfeatures = 3000)
  sub <- ScaleData(sub) |> RunPCA(npcs = n_pcs, verbose = FALSE)
  r2 <- rbind(r2, pc_covariate_r2(sub, setdiff(covs, "cell_type"), "pca", n_pcs,
                                  paste("PCA within", ct)))
}

# 4. Test Harmony correction on donor (or pool/batch if available) 
batch_var <- if ("pool" %in% names(obj[[]])) "pool" else "donor_id"
obj <- RunHarmony(obj, group.by.vars = batch_var, dims.use = 1:n_pcs)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_pcs, reduction.name = "umap_harmony")
r2 <- rbind(r2, pc_covariate_r2(obj, covs, "harmony", n_pcs, "Harmony, both cell types"))
write.csv(r2, file.path(out_dir, "pc_covariate_r2.csv"), row.names = FALSE)
print(table(group = inputs$selected$group, sex = inputs$selected$sex))  # confounding check

p_r2 <- ggplot(r2, aes(factor(PC), covariate, fill = R2)) + geom_tile() +
  facet_wrap(~embedding, ncol = 1) + scale_fill_viridis_c(limits = c(0, 1)) +
  labs(title = "Variance in each PC explained by each covariate", x = "PC", y = NULL)
ggsave(file.path(fig_dir, "pc_covariate_r2.png"), p_r2, width = 10, height = 9)

for (red in c("umap_pca", "umap_harmony")) {
  p <- DimPlot(obj, reduction = red, group.by = c("cell_type", "group", "sex", "age_band"),
               ncol = 2, raster = TRUE)
  ggsave(file.path(fig_dir, paste0(red, ".png")), p, width = 12, height = 10)
  p_donor <- DimPlot(obj, reduction = red, group.by = "donor_id", raster = TRUE) + NoLegend()
  ggsave(file.path(fig_dir, paste0(red, "_donor.png")), p_donor, width = 7, height = 6)
}

# 5. Save for further analysis/report
write.csv(data.frame(parameter = c("normalisation", "n_hvg", "hvg_exclusions", "n_pcs",
                                   "max_nuclei_per_donor_celltype", "harmony_variable"),
                     value = c("LogNormalize (1e4)", length(hvg), "MT, ribosomal, sex genes",
                               n_pcs, max_per_donor, batch_var)),
          file.path(out_dir, "processing_parameters.csv"), row.names = FALSE)
saveRDS(obj, file.path(out_dir, "exploration_object.rds"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))