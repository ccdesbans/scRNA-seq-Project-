# Part 4: astrocyte subset, marker validation and exclusion of contaminating clusters

Sys.setenv(SINGLE_CELL_PROJECT_DIR = getwd())
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR")
source(file.path(project_dir, "02_notebooks", "helper_functions.R"))

suppressPackageStartupMessages({ library(Seurat); library(harmony); library(ggplot2) })
set.seed(2026)

out_dir <- file.path(results_dir, "astrocyte"); fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

max_per_donor <- 100L
use_harmony <- TRUE

inputs <- read_inputs()

# 1: Make Seurat object with only astrocyte cell type, run normalization, scaling, PCA, harmony
astro <- make_seurat(load_counts(inputs, sample_nuclei(inputs$meta, "astrocyte",
                                                       max_per_donor)), inputs$genes)
astro <- NormalizeData(astro) |> FindVariableFeatures(nfeatures = 2000) |> ScaleData() |>
  RunPCA(npcs = 15, verbose = FALSE)
reduction <- "pca"
if (use_harmony) { astro <- RunHarmony(astro, group.by.vars = "donor_id"); reduction <- "harmony" }
astro <- FindNeighbors(astro, reduction = reduction, dims = 1:15) |>
  FindClusters(resolution = 0.3) |> RunUMAP(reduction = reduction, dims = 1:15)

# 2. Marker sets and scoring: astrocyte identity and contaminating cell types
markers <- list(
  astrocyte       = c("GFAP", "AQP4", "SLC1A2", "GJA1"),
  perivascular_mf = c("MRC1", "F13A1", "LYVE1", "CD163"),
  t_cell          = c("CD3E", "SKAP1", "CD247"),
  microglia       = c("P2RY12", "CX3CR1", "TMEM119", "CSF1R", "AIF1"),
  oligodendrocyte = c("PLP1", "MBP", "MOBP", "ST18"),
  neuron          = c("SNAP25", "RBFOX3", "SYT1"),
  reactive_astrocyte = c("CD44", "SERPINA3", "C3", "CHI3L1", "CRYAB", "MAOB", "TNC"))
markers <- lapply(markers, intersect, rownames(astro))
print(lengths(markers))  # check that the marker genes were found

for (s in names(markers)) {
  astro <- AddModuleScore(astro, features = list(markers[[s]]), name = paste0("score_", s))
  astro[[paste0("score_", s)]] <- astro[[paste0("score_", s, "1")]][, 1]
  astro[[paste0("score_", s, "1")]] <- NULL
}
score_cols <- paste0("score_", names(markers))
cluster_scores <- aggregate(astro@meta.data[, score_cols], list(cluster = astro$seurat_clusters), mean)
cluster_scores$n_nuclei <- as.integer(table(astro$seurat_clusters))
write.csv(cluster_scores, file.path(out_dir, "cluster_marker_scores.csv"), row.names = FALSE)

ggsave(file.path(fig_dir, "marker_dotplot.png"),
       DotPlot(astro, features = markers) + RotatedAxis(), width = 14, height = 6)
ggsave(file.path(fig_dir, "umap_clusters.png"),
       DimPlot(astro, label = TRUE, raster = TRUE) + NoLegend(), width = 6, height = 5)
ggsave(file.path(fig_dir, "umap_group.png"),
       DimPlot(astro, group.by = "group", raster = TRUE), width = 6, height = 5)
ggsave(file.path(fig_dir, "module_scores.png"),
       VlnPlot(astro, features = score_cols, pt.size = 0, ncol = 4), width = 16, height = 8)

# 3. Exclude neuron-contaminated nuclei from ALL astrocytes
# Select neuronal-contaminated clusters after reviewing marker scores.
neuron_clusters <- c("12", "18")
print(neuron_clusters)

neuron_genes <- c("SNAP25", "SYT1", "RBFOX3", "STMN2", "GAP43", "NRGN")

# Score every astrocyte nucleus, block by block
nf <- marker_fraction_all(inputs, "astrocyte", neuron_genes)

# Calibrate on the subsample: contaminated clusters vs clean clusters
nf_sub <- nf[match(colnames(astro), nf$nucleus_id), ]
in_bad <- as.character(astro$seurat_clusters) %in% neuron_clusters
stopifnot(any(in_bad))                 # stops if no candidate cluster was found
print(summary(nf_sub$frac[in_bad]))    # candidate contaminated clusters
print(summary(nf_sub$frac[!in_bad]))   # clean clusters

# Threshold: above 99% of nuclei in the clean clusters
threshold <- quantile(nf_sub$frac[!in_bad], 0.99)
caught <- mean(nf_sub$frac[in_bad] > threshold)
cat("Threshold:", signif(threshold, 3), "| contaminated-cluster nuclei caught:",
    round(100 * caught), "%\n")

# Check plot: the two distributions should separate around the dashed line
p_nf <- ggplot(data.frame(frac = nf_sub$frac + 1e-5,
                          set = ifelse(in_bad, "neuron clusters", "other clusters")),
               aes(frac, fill = set)) +
  geom_density(alpha = 0.5) + scale_x_log10() +
  geom_vline(xintercept = threshold, linetype = "dashed") +
  labs(x = "Fraction of counts from neuron genes (log scale)", y = "Density", fill = NULL)
ggsave(file.path(fig_dir, "neuron_fraction_threshold.png"), p_nf, width = 7, height = 4)

# Excluded = sampled nuclei in those clusters + ANY astrocyte nucleus above threshold
excluded_ids <- union(colnames(astro)[in_bad], nf$nucleus_id[nf$frac > threshold])
cat("Excluded:", length(excluded_ids), "of", nrow(nf), "astrocyte nuclei (",
    round(100 * length(excluded_ids) / nrow(nf), 1), "% )\n")

# 4. Save (no line after this may overwrite excluded_ids)
saveRDS(excluded_ids, file.path(out_dir, "excluded_astrocyte_ids.rds"))
write.csv(nf, file.path(out_dir, "neuron_fraction_all_astrocytes.csv"), row.names = FALSE)
write.csv(data.frame(
  clusters = paste(neuron_clusters, collapse = ","),
  marker_genes = paste(neuron_genes, collapse = ","),
  threshold = signif(threshold, 3),
  pct_cluster_nuclei_caught = round(100 * caught, 1),
  sampled_astrocytes = ncol(astro),
  total_astrocytes = nrow(nf),
  excluded = length(excluded_ids),
  pct_excluded = round(100 * length(excluded_ids) / nrow(nf), 1)),
  file.path(out_dir, "exclusion_summary.csv"), row.names = FALSE)
saveRDS(astro, file.path(out_dir, "astrocyte_object.rds"))
