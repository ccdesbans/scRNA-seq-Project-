# Microglia and astrocytes in Alzheimer's disease
# Part 2: descriptive QC tables, figures and checkup notes
# This script reads saved metadata; it does not repeat expression extraction.

# 1. Setup ----------------------------------------------------------------
library(ggplot2)
set.seed(2026)
theme_set(theme_minimal(base_size = 12))

# Locate the existing project and its saved results
project_dir <- path.expand("~/Desktop/single cell projekat")

# Read previously prepared metadata
data_dir <- file.path(project_dir, "results")

# Save the QC review outputs
review_dir <- file.path(project_dir, "results", "checkup_review")
figure_dir <- file.path(review_dir, "figures")
min_nuclei <- 30L # Exploratory donor-cell-type criterion; not a nucleus filter.
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Import and validate saved metadata ------------------------------------
selected <- read.csv(file.path(data_dir, "selected_donors.csv"))
qc <- readRDS(file.path(data_dir, "verified_nuclei_metadata.rds"))
manifest <- read.csv(file.path(data_dir, "expression_block_manifest.csv"))
selected$group <- factor(selected$group, c("Control", "AD"))
selected$age_band <- factor(selected$age_band, c("65-74", "75-79", "80+"))
qc$group <- factor(qc$group, c("Control", "AD"))
stopifnot(!anyDuplicated(selected$donor_id), !anyNA(qc$nucleus_id),
          !anyDuplicated(qc$nucleus_id),
          all(qc$donor_id %in% selected$donor_id),
          sum(manifest$n_nuclei) == nrow(qc))

# 3. Utility functions ----------------------------------------------------
# Use the same colours for diagnosis groups across all QC plots.
group_colours <- c(Control = "#D87568", AD = "#159AA0")
group_fill <- function() scale_fill_manual(values = group_colours)
save_table <- function(x, name) {
  write.csv(x, file.path(review_dir, name), row.names = FALSE)
}

# 4. Donor selection ------------------------------------------------------
donor_counts <- as.data.frame(table(group = selected$group, sex = selected$sex))
age_counts <- as.data.frame(table(age_band = selected$age_band, group = selected$group))
print(donor_counts)
print(age_counts)
save_table(donor_counts, "donor_counts.csv")
save_table(age_counts, "age_counts.csv")

p_donors <- ggplot(selected, aes(group, fill = sex)) +
  geom_bar(position = "dodge") +
  labs(title = "Selected donors in the MSSM cohort",
       subtitle = "Preliminary selection: recorded AD/control labels and age 65+",
       x = "Analysis group", y = "Number of donors", fill = "Recorded sex")

# Proportions make age imbalance visible despite unequal group sizes.
p_age <- ggplot(selected, aes(group, fill = age_band)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  labs(title = "Age composition of the selected groups",
       subtitle = "80+ combines exact ages of 80+ and unspecified ages of 80+",
       x = "Analysis group", y = "Proportion of donors", fill = "Age band")

# 5. Nucleus-level QC -----------------------------------------------------
# These are matrix-derived values, not the original source QC fields.
nucleus_counts <- as.data.frame(table(cell_type = qc$cell_type, group = qc$group))
qc_medians <- aggregate(cbind(n_genes_X, n_counts_X, percent_mt_X) ~ cell_type + group,
                        data = qc, FUN = median)
basic_checks <- data.frame(
  check = c("Missing or non-finite QC values", "Zero or negative total counts",
            "Zero or negative detected genes", "Counts lower than detected genes"),
  n_nuclei = c(
    sum(!is.finite(qc$n_counts_X) | !is.finite(qc$n_genes_X) |
          !is.finite(qc$percent_mt_X)),
    sum(qc$n_counts_X <= 0, na.rm = TRUE),
    sum(qc$n_genes_X <= 0, na.rm = TRUE),
    sum(qc$n_counts_X < qc$n_genes_X, na.rm = TRUE)))
print(nucleus_counts)
print(qc_medians)
print(basic_checks)
save_table(nucleus_counts, "nucleus_counts.csv")
save_table(qc_medians, "matrix_QC_medians.csv")
save_table(basic_checks, "basic_QC_checks.csv")

p_genes <- ggplot(qc, aes(group, n_genes_X, fill = group)) +
  geom_violin(scale = "width", trim = TRUE) +
  facet_wrap(~cell_type, scales = "free_y") + group_fill() +
  labs(title = "Detected genes per nucleus",
       subtitle = "Recalculated from extracted expression; panel scales differ",
       x = "Analysis group", y = "Detected genes", fill = "Group")
p_counts <- ggplot(qc, aes(group, n_counts_X, fill = group)) +
  geom_violin(scale = "width", trim = TRUE) + scale_y_log10() +
  facet_wrap(~cell_type, scales = "free_y") + group_fill() +
  labs(title = "Total counts per nucleus",
       subtitle = "Recalculated from extracted expression; panel scales differ",
       x = "Analysis group", y = "Total counts (log10 scale)", fill = "Group")
p_mt <- ggplot(qc, aes(group, percent_mt_X, fill = group)) +
  geom_violin(scale = "width", trim = TRUE) +
  facet_wrap(~cell_type) + group_fill() +
  labs(title = "Mitochondrial counts per nucleus",
       x = "Analysis group", y = "Mitochondrial counts (%)", fill = "Group")

# Retain original QC fields; do not add counts to force agreement.
qc$count_difference_percent <- 100 * (qc$n_counts - qc$n_counts_X) / qc$n_counts
difference_summary <- aggregate(count_difference_percent ~ cell_type + group,
                                data = qc, FUN = median)
save_table(difference_summary, "source_matrix_difference_medians.csv")

# 6. Nuclei per donor and exploratory pseudobulk eligibility ----------------
# Include zero-cell combinations, not just donors observed in each population.
nuclei_per_donor <- as.data.frame(table(
  donor_id = factor(qc$donor_id, levels = selected$donor_id),
  cell_type = factor(qc$cell_type, c("microglial cell", "astrocyte"))))
names(nuclei_per_donor)[3] <- "n_nuclei"
nuclei_per_donor$group <- selected$group[
  match(nuclei_per_donor$donor_id, selected$donor_id)]
# Summarise nucleus availability by cell type and diagnosis group
summary_values <- aggregate(
  n_nuclei ~ cell_type + group,
  data = nuclei_per_donor,
  FUN = function(x) {
    c(
      n_selected_donors = length(x),
      n_donors_with_nuclei = sum(x > 0),
      total_nuclei = sum(x),
      mean_nuclei_per_donor = mean(x),
      median_nuclei_per_donor = median(x)
    )
  }
)

# Convert the summary statistics into separate columns
donor_summary <- cbind(
  summary_values[c("cell_type", "group")],
  as.data.frame(summary_values$n_nuclei)
)

# Display and save the donor summary
print(donor_summary)
save_table(donor_summary, "donor_nucleus_summary.csv")
nuclei_per_donor$eligible_at_30 <- nuclei_per_donor$n_nuclei >= min_nuclei
eligible_counts <- with(nuclei_per_donor,
  as.data.frame(table(cell_type[eligible_at_30], group[eligible_at_30])))
names(eligible_counts) <- c("cell_type", "group", "n_donors")
print(eligible_counts)
save_table(nuclei_per_donor, "donor_celltype_eligibility.csv")
save_table(eligible_counts, "eligible_donor_counts.csv")

p_nuclei <- ggplot(nuclei_per_donor, aes(group, n_nuclei, fill = group))+ 
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.25, size = 0.7) +
  geom_hline(yintercept = min_nuclei, linetype = "dashed") +
  facet_wrap(~cell_type, scales = "free_y") + group_fill() +
  labs(title = "Available nuclei per donor",
       subtitle = "Dashed line: exploratory threshold of 30 nuclei; no removal applied",
       x = "Analysis group", y = "Number of nuclei per donor") + guides(fill = "none")

# 7. Export figures -------------------------------------------------------
plots <- list(donor_composition = p_donors, age_composition = p_age,
              detected_genes = p_genes, total_counts = p_counts,
              mitochondrial_counts = p_mt, nuclei_per_donor = p_nuclei)
for (name in names(plots)) {
  ggsave(file.path(figure_dir, paste0(name, ".png")), plot = plots[[name]],
         width = 10, height = 5.5, dpi = 220)
}

# 8. Interpretation and next steps ----------------------------------------
writeLines(c(
  "STATUS: preliminary donor selection and descriptive QC; not a final filter set.",
  "No additional nucleus-level filtering has been applied.",
  "The 30-nucleus donor-cell-type criterion is exploratory, not yet applied.",
  "QC differences are descriptive and do not establish a disease effect.",
  "Authors' cell-type annotations require marker validation.",
  "Age imbalance and unspecified 80+ ages require a justified analysis strategy.",
  "Source versus matrix QC discrepancies and original count provenance remain open.",
  "Seek exact age, technical batch and post-mortem interval where available.",
  "Blocks are storage units, not independent biological replicates.",
  "Next: Seurat processing, marker validation, donor-level pseudobulk and enrichment."
), file.path(review_dir, "interpretation_and_next_steps.txt"))
capture.output(sessionInfo(), file = file.path(review_dir, "sessionInfo.txt"))
message("QC review saved to: ", review_dir)

