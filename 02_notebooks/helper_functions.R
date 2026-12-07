# Microglia and astrocytes in Alzheimer's disease
# Shared helpers for the microglia and astrocyte analyses.

#Install Packages Once
# install.packages(c("Seurat", "harmony", "ggplot2", "ggrepel", "pheatmap", "msigdbr", "BiocManager"))
# BiocManager::install(c("edgeR", "limma", "fgsea", "clusterProfiler", "org.Hs.eg.db"))

library(Seurat)
library(harmony)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(msigdbr)
library(edgeR)
library(limma)
library(fgsea)
library(clusterProfiler)
library(org.Hs.eg.db)
library(Matrix)

# Setup 
set.seed(2026)
theme_set(theme_minimal(base_size = 12))

# Locate the existing project and its saved results
Sys.setenv(SINGLE_CELL_PROJECT_DIR = path.expand("~/Desktop/AIDA/scRNA Transcriptomics/Project"))
project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR", unset = getwd())
input_file <- file.path(project_dir,"01_data", "raw_data",
                        "0e853475-e298-4b09-881a-ed0b60d5a8c9.h5ad")
# Read previously prepared metadata
results_dir <- file.path(project_dir, "results")

# Read the outputs of 01_prepare_data.R and add donor-level fields to each nucleus.
read_inputs <- function() {
  selected <- read.csv(file.path(results_dir, "selected_donors.csv"))
  selected$group <- factor(selected$group, c("Control", "AD"))
  selected$age_band <- factor(selected$age_band, c("65-74", "75-79", "80+"))
  meta <- readRDS(file.path(results_dir, "verified_nuclei_metadata.rds"))
  meta$group <- factor(as.character(meta$group), c("Control", "AD"))
  for (v in setdiff(names(selected), names(meta))) {
    meta[[v]] <- selected[[v]][match(meta$donor_id, selected$donor_id)]
  }
  manifest <- read.csv(file.path(results_dir, "expression_block_manifest.csv"))
  # Blocks are consecutive chunks of the metadata, in the same order.
  meta$block <- rep(manifest$block_id, manifest$n_nuclei)
  list(selected = selected, meta = meta, manifest = manifest,
       genes = read.csv(file.path(results_dir, "gene_annotation.csv")))
}

# Choose nuclei, optionally capped per donor and cell type (for exploration only)
sample_nuclei <- function(meta, cell_types, max_per_donor = Inf, seed = 2026) {
  meta <- meta[meta$cell_type %in% cell_types, ]
  set.seed(seed)
  idx <- split(seq_len(nrow(meta)), paste(meta$donor_id, meta$cell_type))
  keep <- unlist(lapply(idx, function(i)
    if (length(i) > max_per_donor) sample(i, max_per_donor) else i))
  meta$nucleus_id[sort(keep)]
}

# Load the counts for chosen nuclei, reading only the blocks that contain them
load_counts <- function(inputs, nucleus_ids) {
  wanted <- inputs$meta[inputs$meta$nucleus_id %in% nucleus_ids, ]
  pieces <- lapply(unique(wanted$block), function(b) {
    block <- readRDS(file.path(project_dir, inputs$manifest$file[b]))
    block$expression[, wanted$nucleus_id[wanted$block == b], drop = FALSE]
  })
  counts <- do.call(cbind, pieces)
  md <- wanted[match(colnames(counts), wanted$nucleus_id), ]
  rownames(md) <- md$nucleus_id
  stopifnot(identical(colnames(counts), rownames(md)))
  list(counts = counts, meta = md)
}

# Seurat needs readable gene names; keep Ensembl IDs where no symbol exists
make_seurat <- function(loaded, genes) {
  counts <- loaded$counts
  sym <- genes$gene_name[match(rownames(counts), genes$gene_id)]
  missing <- is.na(sym) | sym == ""
  sym[missing] <- rownames(counts)[missing]
  rownames(counts) <- make.unique(sym)
  Seurat::CreateSeuratObject(counts = counts, meta.data = loaded$meta, min.cells = 10)
}

# R² of each PC explained by each covariate (one linear model per covariate)
pc_covariate_r2 <- function(obj, covariates, reduction, n_pcs, label) {
  pcs <- Seurat::Embeddings(obj, reduction)[, seq_len(n_pcs), drop = FALSE]
  md <- obj[[]]
  do.call(rbind, lapply(covariates, function(v) {
    ok <- !is.na(md[[v]])
    P <- pcs[ok, , drop = FALSE]
    fitted <- qr.fitted(qr(model.matrix(~ md[[v]][ok])), P)
    data.frame(embedding = label, covariate = v, PC = seq_len(n_pcs),
               R2 = 1 - colSums((P - fitted)^2) / colSums(sweep(P, 2, colMeans(P))^2))
  }))
}

# Sum raw counts per donor for one cell type, block by block (low memory)
aggregate_pseudobulk <- function(inputs, cell_type, keep_ids = NULL) {
  meta <- inputs$meta[inputs$meta$cell_type == cell_type, ]
  if (!is.null(keep_ids)) meta <- meta[meta$nucleus_id %in% keep_ids, ]
  donors <- inputs$selected$donor_id
  pb <- Matrix(0, nrow(inputs$genes), length(donors), sparse = TRUE,
               dimnames = list(inputs$genes$gene_id, donors))
  for (b in unique(meta$block)) {
    block <- readRDS(file.path(project_dir, inputs$manifest$file[b]))
    md <- meta[meta$block == b, ]
    X <- block$expression[, md$nucleus_id, drop = FALSE]
    D <- fac2sparse(factor(md$donor_id, levels = donors), drop.unused.levels = FALSE)
    pb <- pb + X %*% t(D)
    message("Pseudobulk ", cell_type, ": block ", b)
  }
  list(counts = as.matrix(pb),
       n_nuclei = setNames(as.integer(table(factor(meta$donor_id, levels = donors))), donors))
}

# edgeR quasi-likelihood DE on donor-level pseudobulk
run_edger <- function(pb, selected, genes, min_nuclei = 30,
                      design_formula = ~ group + sex + age_band,
                      coef = "groupAD", donors = NULL) {
  samples <- selected[match(colnames(pb$counts), selected$donor_id), ]
  samples$n_nuclei <- pb$n_nuclei[samples$donor_id]
  keep <- samples$n_nuclei >= min_nuclei
  if (!is.null(donors)) keep <- keep & samples$donor_id %in% donors
  samples <- droplevels(samples[keep, ])
  rownames(samples) <- samples$donor_id
  stopifnot(nlevels(samples$group) == 2)
  design <- model.matrix(design_formula, data = samples)
  stopifnot(qr(design)$rank == ncol(design))
  y <- edgeR::DGEList(pb$counts[, samples$donor_id], group = samples$group,
                      genes = genes[match(rownames(pb$counts), genes$gene_id), ])
  y <- y[edgeR::filterByExpr(y, design = design), , keep.lib.sizes = FALSE]
  y <- edgeR::normLibSizes(y)       # use calcNormFactors(y) if edgeR < 4.0
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  res <- edgeR::glmQLFTest(fit, coef = coef)
  list(y = y, fit = fit, design = design, samples = samples,
       table = edgeR::topTags(res, n = Inf)$table)
}

# Signed ranking for GSEA; keeps the strongest entry when IDs share a symbol
make_ranks <- function(table) {
  t <- table[!is.na(table$gene_name) & table$gene_name != "", ]
  score <- sign(t$logFC) * -log10(t$PValue)
  o <- order(-abs(score)); t <- t[o, ]; score <- score[o]
  keep <- !duplicated(t$gene_name)
  sort(setNames(score[keep], t$gene_name[keep]), decreasing = TRUE)
}

# MSigDB gene sets (works with old and new msigdbr argument names)
get_gene_sets <- function(collection, subcollection = NULL) {
  m <- if ("collection" %in% names(formals(msigdbr::msigdbr))) {
    msigdbr::msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection)
  } else {
    msigdbr::msigdbr(species = "Homo sapiens", category = collection, subcategory = subcollection)
  }
  split(m$gene_symbol, m$gs_name)
}

# Fraction of each nucleus's counts that come from a gene set, for all nuclei of one cell type, reading one block at a time
marker_fraction_all <- function(inputs, cell_type, gene_names) {
  gene_ids <- inputs$genes$gene_id[inputs$genes$gene_name %in% gene_names]
  meta <- inputs$meta[inputs$meta$cell_type == cell_type, ]
  out <- lapply(unique(meta$block), function(b) {
    block <- readRDS(file.path(project_dir, inputs$manifest$file[b]))
    md <- meta[meta$block == b, ]
    X <- block$expression[, md$nucleus_id, drop = FALSE]
    data.frame(nucleus_id = md$nucleus_id,
               frac = colSums(X[gene_ids, , drop = FALSE]) / colSums(X))
  })
  do.call(rbind, out)
}