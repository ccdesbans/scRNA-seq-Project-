# scRNA-seq-Project: Population-Scale Cross-Disorder Atlas of the Human Prefrontal Cortex at Single-Cell Resolution

## Research Question
How are microglia and astrocytes transcriptionally altered in Alzheimer's disease (AD), and which gene expression change patterns are similar or different between these cell types? 

## Dataset: Population-scale cross-disorder atlas of the human prefrontal cortex at single-cell resolution
The study analyzed brain samples from 1,494 human donors, including neurotypical controls and individuals with eight major brain-related conditions: Alzheimer’s disease, diffuse Lewy body disease, vascular dementia, Parkinson’s disease, tauopathies, frontotemporal dementia, schizophrenia, and bipolar disorder. In total, the dataset includes over 6.3 million single nuclei from the dorsolateral prefrontal cortex (DLPFC). The cohort is diverse: nearly half of all donors displayed neuropsychiatric symptoms, and about one fifth carried multiple diagnoses. The atlas provides a rich characterization of neurons, glial cells, immune cells, and vascular-associated cells, enabling comparisons across both aging and disease states.

Preprint publication (bioRxiv):
https://doi.org/10.1101/2024.10.31.24316513

CellxGene Portal (CZI Science):
https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f

Chosen Cohort: MSSM cohort 
This specific cohort, which includes 50 diseases and over 4,000,000 cells, was chosen to analyze the greatest amount of data with our selected interest in AD, to best interpret our gene expression differences results within microglial and astrocyte cell types. 

## Methods
### Quality Control/Filtering
AD and control donors were selected, and nuclei were filtered on the provided QC metadata (`01_prepare_data.R`, `02_QC_review.R`). Microglia and astrocytes were then subset using the atlas cell-type annotations. Contaminating nuclei with neuronal signal were removed with a per-nucleus neuron-gene read-fraction threshold, calibrated on contaminated clusters (2.7% of microglia and 1.2% of astrocytes excluded).
### Clustering/Dimensionality Reduction
For each cell type, up to 100 nuclei per donor were sampled for exploration. Data were log-normalised in Seurat, and 2,000 highly variable genes were scaled and reduced to 15 principal components. Donor effects were corrected with Harmony. Nuclei were clustered with graph-based (Louvain) clustering at resolution 0.3 and shown on a UMAP. Covariate–PC R² was used to check for technical effects.
### Cluster Identification + Gene Differential Expression 
Clusters were annotated with module scores for cell-identity markers (microglia, astrocytes), activation states (DAM-like, reactive astrocyte) and contaminants (neurons, oligodendrocytes, perivascular macrophages, T cells). Clusters with neuronal contamination were excluded. For differential expression, raw counts from all retained nuclei were summed per donor (pseudobulk) and tested with edgeR quasi-likelihood (`~ group + sex + age_band`, ≥ 30 nuclei per donor, FDR < 0.05). Sensitivity analyses varied the minimum number of nuclei, the age adjustment and the contamination exclusion.
### Pathway Enrichment Analysis 
All tested genes were ranked by their AD-vs-control statistic and analysed with pre-ranked GSEA (fgsea) against MSigDB Hallmark, GO Biological Process and Reactome collections, plus custom microglia and astrocyte state gene sets. GO over-representation analysis (clusterProfiler) of significant genes was used as a complementary check. Microglia and astrocyte results were then compared by gene and by pathway.
## Main Results 
Microglia(443 donors): 1,728 differentially expressed genes (890 up, 838 down). *APOE*, *GPNMB* and *CHI3L1* were increased, and the homeostatic genes *CX3CR1* and *BIN1* were decreased. A DAM-like gene set trended upwards (NES 1.56, FDR 0.051), and TNFα/NF-κB and immediate-early stress genes were reduced.

Astrocytes(469 donors): 4,574 differentially expressed genes (1,944 up, 2,630 down). Cytoskeletal, ECM and reactive genes (*NES*, *VIM*, *NPNT*, *NHSL2*) were increased. Homeostatic transporters (*SLC1A2*, *SLC1A3*, *GLUL*) and genes for oxidative phosphorylation, fatty-acid metabolism and cholesterol synthesis were decreased.

Comparison: log2 fold changes were only weakly correlated (r = 0.36). 563 genes were significant in both cell types, 89% of them in the same direction. Translation and ribosome pathways were down, and endocytosis pathways up, in both. *APOE*, *APOC1* and *CD9* changed in opposite directions (up in microglia, down in astrocytes).

Results were robust across sensitivity analyses (logFC correlations 0.94–1.00).
## Interpretation
The AD response in glia is largely cell-type-specific. Microglia shift away from homeostasis towards a DAM-like phagocytic, lipid-handling state. Astrocytes lose metabolic and homeostatic support functions and show structural remodelling and partial reactivity. Both cell types share reduced translation and increased endocytic activity. Opposite changes in apolipoprotein genes suggest that lipid handling shifts from astrocytes towards microglia in AD.
## Limitations
- Post-mortem tissue: cause of death, agonal state and post-mortem interval may affect stress and translation genes
- Pseudobulk averages all nuclei per donor, so it can't separate changes within cells from changes in subpopulation proportions (for example, DAM or reactive subsets)
- Astrocytes had more nuclei per donor, so "cell-type-specific" results partly reflect differences in statistical power. No formal interaction test was performed
- Observational, single-cohort RNA data: results show association, not cause, and don't measure protein or function. Validation in an independent cohort is needed
## Authors 
Claire Desbans, Sara Eltabey, and Teodora Pljakic 
