# Part 4: microglia subset, marker validation and exclusion of contaminating clusters

Sys.setenv(SINGLE_CELL_PROJECT_DIR = path.expand("~/Desktop/AIDA/scRNA Transcriptomics/Project"))
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR")
source(file.path(project_dir, "02_notebooks", "helper_functions.R"))

suppressPackageStartupMessages({ library(Seurat); library(harmony); library(ggplot2) })
set.seed(2026)

out_dir <- file.path(results_dir, "microglia"); fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

max_per_donor <- 100L
use_harmony <- TRUE

inputs <- read_inputs()

# 1: Make Seurat object with only microglia cell type, run normalization, scaling, PCA, harmony
mg <- make_seurat(load_counts(inputs, sample_nuclei(inputs$meta, "microglial cell",
                                                    max_per_donor)), inputs$genes)
mg <- NormalizeData(mg) |> FindVariableFeatures(nfeatures = 2000) |> ScaleData() |>
  RunPCA(npcs = 15, verbose = FALSE)
reduction <- "pca"
if (use_harmony) { mg <- RunHarmony(mg, group.by.vars = "donor_id"); reduction <- "harmony" }
mg <- FindNeighbors(mg, reduction = reduction, dims = 1:15) |>
  FindClusters(resolution = 0.3) |> RunUMAP(reduction = reduction, dims = 1:15)

# 2. Marker sets and scoring: microglia identity, contaminants and disease-associated states
markers <- list(
  microglia       = c("P2RY12", "CX3CR1", "TMEM119", "CSF1R", "SPI1", "C3", "DOCK8", "AIF1"),
  perivascular_mf = c("MRC1", "F13A1", "LYVE1", "CD163"),
  t_cell          = c("CD3E", "SKAP1", "CD247"),
  astrocyte       = c("GFAP", "AQP4", "SLC1A2", "GJA1"),
  oligodendrocyte = c("PLP1", "MBP", "MOBP", "ST18"),
  neuron          = c("SNAP25", "RBFOX3", "SYT1"),
  dam_like        = c("APOE", "SPP1", "GPNMB", "TREM2", "CD74", "TYROBP"))
markers <- lapply(markers, intersect, rownames(mg))
print(lengths(markers))  # check that the marker genes were found

for (s in names(markers)) {
  mg <- AddModuleScore(mg, features = list(markers[[s]]), name = paste0("score_", s))
  mg[[paste0("score_", s)]] <- mg[[paste0("score_", s, "1")]][, 1]
  mg[[paste0("score_", s, "1")]] <- NULL
}
score_cols <- paste0("score_", names(markers))
cluster_scores <- aggregate(mg@meta.data[, score_cols], list(cluster = mg$seurat_clusters), mean)
cluster_scores$n_nuclei <- as.integer(table(mg$seurat_clusters))
write.csv(cluster_scores, file.path(out_dir, "cluster_marker_scores.csv"), row.names = FALSE)

ggsave(file.path(fig_dir, "marker_dotplot.png"),
       DotPlot(mg, features = markers) + RotatedAxis(), width = 14, height = 6)
ggsave(file.path(fig_dir, "umap_clusters.png"),
       DimPlot(mg, label = TRUE, raster = TRUE) + NoLegend(), width = 6, height = 5)
ggsave(file.path(fig_dir, "umap_group.png"),
       DimPlot(mg, group.by = "group", raster = TRUE), width = 6, height = 5)
ggsave(file.path(fig_dir, "module_scores.png"),
       VlnPlot(mg, features = score_cols, pt.size = 0, ncol = 4), width = 16, height = 8)

# 3. Exclude neuron-contaminated nuclei from ALL microglia 
# Clusters judged neuron-contaminated from cluster_marker_scores.csv and the dot plot
neuron_clusters <- c("10", "46", "39")
print(table(mg$seurat_clusters)[neuron_clusters])  

neuron_genes <- c("SNAP25", "SYT1", "RBFOX3", "STMN2", "GAP43", "NRGN")

# Score every microglial nucleus, block by block
nf <- marker_fraction_all(inputs, "microglial cell", neuron_genes)

# Calibrate on the subsample: contaminated clusters vs clean clusters
nf_sub <- nf[match(colnames(mg), nf$nucleus_id), ]
in_bad <- as.character(mg$seurat_clusters) %in% neuron_clusters
stopifnot(any(in_bad))                 # stops if no cluster was listed
print(summary(nf_sub$frac[in_bad]))    # contaminated clusters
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

# Excluded = sampled nuclei in those clusters + ANY microglial nucleus above threshold
excluded_ids <- union(colnames(mg)[in_bad], nf$nucleus_id[nf$frac > threshold])
cat("Excluded:", length(excluded_ids), "of", nrow(nf), "microglial nuclei (",
    round(100 * length(excluded_ids) / nrow(nf), 1), "%)\n")

# 4. Save (no line after this may overwrite excluded_ids)
saveRDS(excluded_ids, file.path(out_dir, "excluded_microglia_ids.rds"))
write.csv(nf, file.path(out_dir, "neuron_fraction_all_microglia.csv"), row.names = FALSE)
write.csv(data.frame(
  clusters = paste(neuron_clusters, collapse = ","),
  marker_genes = paste(neuron_genes, collapse = ","),
  threshold = signif(threshold, 3),
  pct_cluster_nuclei_caught = round(100 * caught, 1),
  sampled_microglia = ncol(mg),
  total_microglia = nrow(nf),
  excluded = length(excluded_ids),
  pct_excluded = round(100 * length(excluded_ids) / nrow(nf), 1)),
  file.path(out_dir, "exclusion_summary.csv"), row.names = FALSE)
saveRDS(mg, file.path(out_dir, "microglia_object.rds"))