DATA HANDOVER: MICROGLIA AND ASTROCYTES IN ALZHEIMER’S DISEASE

1. PURPOSE

These files contain the preliminary AD/control subset extracted from the MSSM cohort of the human dorsolateral prefrontal cortex atlas.

Research question:
How are microglia and astrocytes transcriptionally altered in Alzheimer’s disease?

The data are prepared for downstream analysis in R. Normalisation, PCA, clustering, UMAP, marker validation, differential expression and pathway enrichment have not yet been performed.


2. CURRENT DONOR SELECTION

Controls:
Disease labelled “normal” and AD_status labelled “No”.

AD:
Disease labelled “dementia || Alzheimer disease” and AD_status labelled “Yes”.

Age:
65 years or older, including donors labelled “80 years and older”. Unspecified 80+ ages were not converted into exact ages.

Selected donors:
165 controls and 313 AD donors.

These criteria remain preliminary. Age imbalance persists, and final analysis choices should be agreed across the group.


3. AVAILABLE NUCLEI

Astrocytes:
79,082 control nuclei and 151,331 AD nuclei.

Microglia:
28,330 control nuclei and 63,760 AD nuclei.

Total:
322,503 nuclei.

One AD donor has no microglial nuclei. Cell-type labels are inherited from the authors and require marker-based validation.


4. FILES AND LOCATIONS

results/expression_blocks/block_001.rds
…
results/expression_blocks/block_162.rds

Expression is stored in 162 blocks, with up to 2,000 selected nuclei per block. Blocks can contain both populations and multiple donors.

Each block contains:
- expression: a sparse matrix with genes in rows and nuclei in columns;
- metadata: matching nucleus metadata saved during extraction;
- genes: Ensembl identifiers and gene names.

results/verified_nuclei_metadata.rds

The updated metadata for all extracted nuclei. Use this table for the latest QC information, including mitochondrial percentages. Match it to matrix columns using nucleus_id.

results/selected_donors.csv

Donor-level metadata for the selected cohort.

results/gene_annotation.csv

The 34,176 gene identifiers and their names.

results/expression_block_manifest.csv

The list of expression blocks and the number of nuclei in each block.

results/checkup_review/donor_nucleus_summary.csv

Donor and nucleus counts, including mean and median nuclei per selected donor. These summaries include zero-nucleus donor–cell-type combinations.

results/checkup_review/donor_celltype_eligibility.csv

Exploratory eligibility flags based on at least 30 nuclei per donor and cell type.


5. VALIDATION AND QC STATUS

Extraction checks confirmed matrix dimensions, gene identifiers, nucleus identifiers, metadata order and expression totals.

All extracted expression values were checked and were finite, non-negative and integer-valued. This does not establish the complete processing history or original count provenance.

QC metrics recalculated from expression:
- n_counts_X: total counts per nucleus;
- n_genes_X: number of genes with positive expression;
- percent_mt_X: mitochondrial counts as a percentage of total counts.

Original source fields n_counts and n_genes were retained separately because they differ slightly from matrix-derived metrics. The cause remains unconfirmed.

No additional nucleus-level filtering has been applied.

The proposed minimum of 30 nuclei per donor and cell type has only been flagged. No nuclei were removed on this basis.


6. IMPORTANT POINTS FOR DOWNSTREAM ANALYSIS

Do not load all 162 blocks simultaneously without assessing memory requirements.

Blocks are storage units, not independent samples. Donors are the biological replicates.

Do not analyse each block as an independent AD/control experiment.

Always match metadata to expression columns using nucleus_id and verify the order.

Keep Ensembl gene identifiers and the gene-name mapping available for marker validation and enrichment.

Any downsampling for clustering or UMAP should be documented and distinguished from the data used for pseudobulk analysis.

Agree on donor selection, age handling, technical covariates and pseudobulk eligibility before the main comparisons.


7. TRANSFER

The GitHub code does not include the large expression blocks or nucleus-level metadata. These files must be made available separately through the agreed data-sharing channel.

Keep the directory layout intact or update paths before running the scripts.
