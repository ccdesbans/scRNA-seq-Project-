# Microglia and astrocytes in Alzheimer's disease
# Part 1: donor selection, expression extraction and validation
# Run from the RStudio project containing the original H5AD file.
# Existing matching expression blocks are checked and reused.

# 1. Setup ----------------------------------------------------------------
# Install once if needed: install.packages(c("hdf5r", "Matrix", "ggplot2"))
suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
})

project_dir <- Sys.getenv("SINGLE_CELL_PROJECT_DIR", unset = getwd())
output_dir <- Sys.getenv("SINGLE_CELL_OUTPUT_DIR",
                         unset = file.path(project_dir, "results"))
block_dir <- Sys.getenv("SINGLE_CELL_BLOCK_DIR",
                        unset = file.path(project_dir, "results", "expression_blocks"))
input_file <- file.path(project_dir,
  "0e853475-e298-4b09-881a-ed0b60d5a8c9.h5ad")
block_size <- 2000L
min_age <- 65

stopifnot(file.exists(input_file))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(block_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Utility functions ----------------------------------------------------
# Decode AnnData metadata. Categorical code -1 denotes a missing value.
read_column <- function(group, column) {
  object <- group[[column]]
  if (inherits(object, "H5Group")) {
    codes <- object[["codes"]][]
    categories <- object[["categories"]][]
    return(categories[ifelse(codes < 0, NA_integer_, codes + 1L)])
  }
  object[]
}

# 3. Prepare data ----------------------------------------------------------
# Keeping preparation inside a function ensures the source file is closed.
prepare_data <- function() {
  f <- H5File$new(input_file, mode = "r")
  on.exit(f$close_all(), add = TRUE)
  obs <- f[["obs"]]
  var <- f[["var"]]
  stopifnot(h5attr(f[["X"]], "encoding-type") == "csr_matrix")

  fields <- c("donor_id", "sex", "AD_status", "disease", "development_stage")
  metadata <- as.data.frame(setNames(lapply(fields, function(column) {
    read_column(obs, column)
  }), fields), stringsAsFactors = FALSE)
  donors <- unique(metadata)
  stopifnot(!anyNA(donors$donor_id), !anyDuplicated(donors$donor_id))

  # 4. Donor selection ----------------------------------------------------
  # Strict recorded labels reduce known comorbidity; they do not prove its absence.
  donors$group <- NA_character_
  donors$group[donors$disease == "normal" & donors$AD_status == "No"] <- "Control"
  donors$group[donors$disease == "dementia || Alzheimer disease" &
                 donors$AD_status == "Yes"] <- "AD"

  # Never convert an unspecified 80+ label to an exact age of 80.
  donors$age_80plus_unspecified <-
    donors$development_stage == "80 year-old and over stage"
  donors$age_exact <- NA_real_
  has_exact_age <- grepl("^[0-9]+-year-old stage$", donors$development_stage)
  donors$age_exact[has_exact_age] <- as.numeric(sub(
    "-year-old stage$", "", donors$development_stage[has_exact_age]))
  eligible_age <- (!is.na(donors$age_exact) & donors$age_exact >= min_age) |
    donors$age_80plus_unspecified
  eligible <- eligible_age & !is.na(donors$group)
  eligible[is.na(eligible)] <- FALSE
  donors$selected <- eligible
  selected <- donors[eligible, ]
  selected$group <- factor(selected$group, levels = c("Control", "AD"))
  selected$age_band <- ifelse(selected$age_80plus_unspecified, "80+",
    ifelse(selected$age_exact < 75, "65-74",
           ifelse(selected$age_exact < 80, "75-79", "80+")))
  selected$age_band <- factor(selected$age_band, c("65-74", "75-79", "80+"))

  # 5. Target nuclei and genes --------------------------------------------
  # These are the authors' annotations; marker validation is a later step.
  cell_type <- read_column(obs, "cell_type")
  keep <- metadata$donor_id %in% selected$donor_id &
    cell_type %in% c("microglial cell", "astrocyte")
  qc <- metadata[keep, ]
  qc$cell_type <- cell_type[keep]
  qc$group <- selected$group[match(qc$donor_id, selected$donor_id)]
  qc$n_genes <- read_column(obs, "n_genes")[keep]
  qc$n_counts <- read_column(obs, "n_counts")[keep]
  qc$matrix_row <- which(keep)
  qc$nucleus_id <- read_column(obs, "barcodekey")[keep]
  stopifnot(nrow(qc) > 0, !anyNA(qc$group), !anyNA(qc$nucleus_id),
            !anyDuplicated(qc$nucleus_id))

  genes <- data.frame(gene_id = read_column(var, "_index"),
                      gene_name = read_column(var, "gene_name"))
  stopifnot(!anyNA(genes$gene_id), !anyDuplicated(genes$gene_id))
  stopifnot(identical(as.numeric(h5attr(f[["X"]], "shape")),
                      as.numeric(c(nrow(metadata), nrow(genes)))))
  mt_gene_rows <- which(!is.na(genes$gene_name) & grepl("^MT-", genes$gene_name))
  stopifnot(length(mt_gene_rows) > 0)
  matrix_pointers <- f[["X"]][["indptr"]][]
  extraction_blocks <- split(seq_len(nrow(qc)),
                            ceiling(seq_len(nrow(qc)) / block_size))
  rm(metadata, cell_type)
  invisible(gc())

  # Read a bounded source window, transposing CSR storage to gene-by-nucleus CSC.
  read_matrix_window <- function(first_row, last_row) {
    stopifnot(first_row >= 1, last_row >= first_row,
              last_row < length(matrix_pointers),
              last_row - first_row + 1 <= 5000)
    pointers <- matrix_pointers[seq.int(first_row, last_row + 1)]
    start <- pointers[1]
    end <- pointers[length(pointers)]
    positions <- if (end > start) seq.int(start + 1, end) else integer(0)
    values <- if (length(positions)) f[["X/data"]][positions] else numeric(0)
    indices <- if (length(positions)) f[["X/indices"]][positions] else integer(0)
    sparseMatrix(i = as.integer(indices), p = as.integer(pointers - start),
                 x = as.numeric(values),
                 dims = c(nrow(genes), last_row - first_row + 1),
                 dimnames = list(genes$gene_id, NULL), index1 = FALSE)
  }

  # Read only bounded windows containing the selected nuclei in one block.
  extract_selected_block <- function(metadata_rows) {
    source_rows <- qc$matrix_row[metadata_rows]
    nucleus_ids <- qc$nucleus_id[metadata_rows]
    stopifnot(length(metadata_rows) > 0, length(metadata_rows) <= block_size,
              all(diff(source_rows) > 0))
    window_id <- (source_rows - 1) %/% 5000
    groups <- split(seq_along(source_rows),
                    factor(window_id, levels = unique(window_id)))
    pieces <- lapply(groups, function(positions) {
      rows <- source_rows[positions]
      first <- min(rows)
      window <- read_matrix_window(first, max(rows))
      piece <- window[, rows - first + 1, drop = FALSE]
      colnames(piece) <- nucleus_ids[positions]
      piece
    })
    result <- do.call(cbind, pieces)
    stopifnot(nrow(result) == nrow(genes), ncol(result) == length(metadata_rows),
              identical(colnames(result), nucleus_ids))
    result
  }

  # 6. Expression extraction and validation -------------------------------
  # A saved block is reused only after its genes, nuclei and metadata match.
  verified_metadata <- vector("list", length(extraction_blocks))
  for (b in seq_along(extraction_blocks)) {
    rows <- extraction_blocks[[b]]
    path <- file.path(block_dir, sprintf("block_%03d.rds", b))
    if (file.exists(path)) {
      block <- readRDS(path)
      stopifnot(identical(block$genes$gene_id, genes$gene_id),
                identical(block$genes$gene_name, genes$gene_name),
                identical(rownames(block$expression), genes$gene_id),
                identical(colnames(block$expression), qc$nucleus_id[rows]),
                identical(block$metadata$nucleus_id, qc$nucleus_id[rows]),
                identical(block$metadata$matrix_row, qc$matrix_row[rows]))
      for (column in c("donor_id", "sex", "group", "disease",
                       "AD_status", "development_stage")) {
        stopifnot(identical(as.character(block$metadata[[column]]),
                            as.character(qc[[column]][rows])))
      }
    } else {
      block <- list(expression = extract_selected_block(rows),
                    metadata = qc[rows, ], genes = genes)
      block$metadata$n_counts_X <- as.numeric(colSums(block$expression))
      block$metadata$n_genes_X <- as.numeric(colSums(block$expression > 0))
      temporary_path <- paste0(path, ".tmp")
      saveRDS(block, temporary_path, compress = FALSE)
      stopifnot(file.rename(temporary_path, path))
    }
    stopifnot(nrow(block$expression) == nrow(genes),
              ncol(block$expression) == length(rows),
              nrow(block$metadata) == length(rows))
    validObject(block$expression)
    # Check every stored value without rounding or modifying the matrix.
    values <- block$expression@x
    stopifnot(all(is.finite(values)), all(values >= 0),
              all(values == round(values)))
    md <- qc[rows, ]
    md$n_counts_X <- as.numeric(colSums(block$expression))
    md$n_genes_X <- as.numeric(colSums(block$expression > 0))
    stopifnot(all(md$n_counts_X == block$metadata$n_counts_X),
              all(md$n_genes_X == block$metadata$n_genes_X))
    md$percent_mt_X <- 100 * as.numeric(colSums(
      block$expression[mt_gene_rows, , drop = FALSE])) / md$n_counts_X
    verified_metadata[[b]] <- md
    message("Validated block ", b, " of ", length(extraction_blocks))
    rm(block, values, md)
    invisible(gc())
  }
  qc_verified <- do.call(rbind, verified_metadata)
  rownames(qc_verified) <- qc_verified$nucleus_id
  stopifnot(nrow(qc_verified) == nrow(qc),
            !anyDuplicated(qc_verified$nucleus_id),
            identical(qc_verified$nucleus_id, qc$nucleus_id))

  # 7. Export -------------------------------------------------------------
  manifest <- data.frame(block_id = seq_along(extraction_blocks),
    file = file.path("results", "expression_blocks",
                     sprintf("block_%03d.rds", seq_along(extraction_blocks))),
    n_nuclei = lengths(extraction_blocks))
  write.csv(donors, file.path(output_dir, "all_donors_selection.csv"), row.names = FALSE)
  write.csv(selected, file.path(output_dir, "selected_donors.csv"), row.names = FALSE)
  write.csv(genes, file.path(output_dir, "gene_annotation.csv"), row.names = FALSE)
  write.csv(manifest, file.path(output_dir, "expression_block_manifest.csv"), row.names = FALSE)
  saveRDS(qc_verified, file.path(output_dir, "verified_nuclei_metadata.rds"))
  writeLines(c(
    paste("Source:", f[["uns/title"]][]),
    paste("Source dimensions:", paste(h5attr(f[["X"]], "shape"), collapse = " x ")),
    "All extracted values were checked: finite, non-negative and integer-valued.",
    "Integer-valued data alone do not establish original count provenance.",
    "Source and matrix-derived QC values differ; the cause remains unconfirmed.",
    "No additional nucleus-level filtering was applied.",
    "Cell-type annotations are inherited from the authors."
  ), file.path(output_dir, "source_and_validation_notes.txt"))
  capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo_preparation.txt"))
  print(table(selected$group))
  print(table(qc_verified$cell_type, qc_verified$group))
  invisible(qc_verified)
}

prepare_data()
