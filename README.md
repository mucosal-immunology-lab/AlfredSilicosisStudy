# Alfred Silicosis Study
This repository contains the relevant code for the manuscript:

**Integrated Human and Mouse Single-Cell Profiling Reveals Immune-Stromal Niche Driving Silicosis.**
*Christina Begka, Matthew Macowan, Bailey Cardwell, Anh Thu Dang, Carmel P Daunt, Hayley Barnes, David Pilcher, Glaspole I, Ryan F Hoy, Nicola L Harris, Glen P Westall, Benjamin J Marsland.*

- [Alfred Silicosis Study](#alfred-silicosis-study)
  - [Single-cell RNA sequencing](#single-cell-rna-sequencing)
    - [Data pre-processing and cleaning](#data-pre-processing-and-cleaning)
      - [SoupX removal of ambient mRNA contamination](#soupx-removal-of-ambient-mrna-contamination)
      - [Low-pass filtering and Seurat object assembly](#low-pass-filtering-and-seurat-object-assembly)
      - [SCTransform normalisation and clustering](#sctransform-normalisation-and-clustering)
      - [Identification and removal of doublets](#identification-and-removal-of-doublets)
      - [Batch correction](#batch-correction)
      - [Cluster annotation using marker genes](#cluster-annotation-using-marker-genes)
    - [Exploratory analyses](#exploratory-analyses)
      - [Disease distribution of cell clusters](#disease-distribution-of-cell-clusters)
      - [Donor distribution](#donor-distribution)
      - [Cell cluster hierarchical clustering](#cell-cluster-hierarchical-clustering)
      - [Dot plot of marker genes](#dot-plot-of-marker-genes)
      - [Heatmap of marker gene expression for clusters of interest](#heatmap-of-marker-gene-expression-for-clusters-of-interest)
      - [Disease differential genes within a cell cluster](#disease-differential-genes-within-a-cell-cluster)
    - [Slingshot pseudotime trajectory analysis](#slingshot-pseudotime-trajectory-analysis)
      - [Run Slingshot](#run-slingshot)
      - [Identifying temporally-dynamic genes](#identifying-temporally-dynamic-genes)
      - [Clustering by expression pattern](#clustering-by-expression-pattern)
      - [Seurat-based trajectory clustering](#seurat-based-trajectory-clustering)
      - [Heatmap of expression patterns](#heatmap-of-expression-patterns)
    - [Mapping human signatures to mouse scRNA-seq](#mapping-human-signatures-to-mouse-scrna-seq)
    - [Assessment of disease-relevant cell types via Augur](#assessment-of-disease-relevant-cell-types-via-augur)
    - [Upstream regulator analysis (NicheNet)](#upstream-regulator-analysis-nichenet)


## Single-cell RNA sequencing

Pre-processing of the raw single-cell data was carried out using our in-house Nextflow pipeline, which is detailed further on our bioinformatics hub: [nf-mucimmuno/scRNAseq](https://mucosal-immunology-lab.github.io/bioinformatics-hub/NextFlow/scRNAseq/).

For locally-sequenced data, cell suspensions (~12,000 cells), either from human WLL aliquots or pooled murine samples, were processed on the BD Rhapsody™ Single-Cell Analysis System using the Whole Transcriptome Analysis (WTA) workflow with BD Enhanced WTA V1 adapters, following the manufacturer’s instructions. Libraries were quality-checked on an Agilent 5200 Fragment Analyzer and sequenced on an Illumina NovaSeq 6000.

Publicly available healthy human BAL data from [Mould et al. (2021)](https://pubmed.ncbi.nlm.nih.gov/33079572/) were generated using the 10X Chromium Single Cell 3′ Gene Expression V3 chemistry and were re-processed alongside local sequencing data using the above pipeline for consistency.

<img src="assets/nf-mucimmuno_scRNAseq.png">

### Data pre-processing and cleaning

#### SoupX removal of ambient mRNA contamination

Data had ambient mRNA contamination identified and removed using the SoupX R package (version 1.6.2), using the script: [`1_SoupX.R`](scripts/1_SoupX.R)

```R
# Retrieve script
source(here('scripts', '1_SoupX.R'))

# Run SoupX correction
soupX_correction(export_directory = here('input', '01_scRNAseq', 'export_files'), 
                 data_option = 'GeneFull_Ex50pAS', 
                 PCA_dims = 1:30)
```

#### Low-pass filtering and Seurat object assembly

Using the script: [2_filter_and_assemble_Seurat.R](scripts/2_filter_and_assemble_Seurat.R), quality control metrics were assessed using Scuttle (version 1.16.0), and cells were ultimately filtered based on the following criteria: more than 1,000 total transcripts, over 300 unique transcripts, a log10​-transformed genes-per-UMI ratio greater than 0.8, and mitochondrial mRNA content below 25%.

```R
# Retrieve script
source(here('scripts', '2_filter_and_assemble_Seurat.R'))

# Filter and assemble the Seurat object
filter_and_assemble_Seurat(export_directory = here('input', '01_scRNAseq', 'export_files'),
                           output_file = here('output', '01_Preprocessing', 'srat_step1.rds'),
                           data_option = 'GeneFull_Ex50pAS',
                           project_name = 'Silicosis',
                           cores = 4,
                           min_RNA_count = 1000, 
                           min_RNA_features = 300, 
                           max_percent_Mito = 25, 
                           min_log10GenesPerUMI = 0.8)
```

#### SCTransform normalisation and clustering

Using the script: [3_normalise_and_cluster.R](scripts/3_normalise_and_cluster.R), data underwent Seurat SCTransform-based normalisation, followed by PCA and UMAP steps. Neighbor identification and clustering were performed using the `FindNeighbors` and `FindClusters` functions, respectively. Clusters were identified 0.5 and 5, at resolution intervals of 0.5.

```R
# Retrieve script
source(here('scripts', '3_normalise_and_cluster.R'))

# Normalise using SCTransform and find clusters
srat <- readRDS(here('output', '01_Preprocessing', 'srat_step1.rds'))
srat <- normalise_and_cluster(srat, PCA_dims = 1:30, cluster_resolution = seq(0.5, 5, 0.5), 
                              output_file = here('output', '01_Preprocessing', 'srat_step2.rds'))
```

#### Identification and removal of doublets

Using the script: [4_DoubletFinder.R](scripts/4_DoubletFinder.R), doublets were identified and removed using DoubletFinder (version 2.0.4) using an assumed doublet formation rate of 7.5%. This step was run on the M3 MASSIVE cluster due to the high computational resource requirements, using the code below in an interactive `smux` session.

The `Samplesheet.txt` file is just a `.txt` file containing the library IDs of the different runs, separated by line breaks.

Using the script: [5_keep_singlets.R](scripts/5_keep_singlets.R), only singlets were retained, and data was renormalised, UMAP recalculated, and neighbours and clusters reidentified on cleaned data.

```R
# Load the required function
source(here('scripts', '4_DoubletFinder.R'))

# Retrieve the library IDs from the sample sheet
library_ids <- readLines(here('Samplesheet.txt'))

# Run custom DoubletFinder function to process each library prep step separately
run_DoubletFinder_per_library(srat_file_path = here('output', '01_Preprocessing', 'srat_step2.rds'), 
                              output_file = here('output', '01_Preprocessing', 'srat_step3.rds'),
                              library_ids = library_ids, 
                              resolution = 5, 
                              min_pc2 = 50,
                              project_name = 'Silicosis',
                              cores = 4)

# Recover Seurat object
srat <- readRDS(here('output', '01_Preprocessing', 'srat_step3.rds'))

# Remove doublets
keep_singlets(srat,
              min_gene_count = 3, 
              PCA_dims = 1:30, 
              cluster_resolution = seq(0.5, 5, 0.5),
              output_file = here('output', '01_Preprocessing', 'srat_step4.rds'))
```

#### Batch correction

To account for batch effects arising from differences in library preparation technologies for the human data, the post-SCTransform dataset was split by technology and integrated using canonical correlation analysis (`CCA`) with `k.anchor = 5` via the Seurat `IntegrateLayers` function.

After integration, the layers were rejoined together using `JoinLayers`, collapsing the individual datasets together to recreate the original `counts` and `data` layers.

```R
# Recover Seurat object
srat <- readRDS(here('output', '01_Preprocessing', 'srat_step4.rds'))
options(future.globals.maxSize = 8000 * 1024^2)

# Split datasets and process prior to integration
DefaultAssay(srat) <- 'RNA'
srat <- DietSeurat(srat, assays = 'RNA')

# Identify genes with useful names
gene_names <- rownames(srat)
genes_to_keep <- grep("^(ENSG|LINC)", gene_names, invert = TRUE, value = TRUE)
srat <- subset(srat, features = genes_to_keep)

# Split by sample, and run pre-processing steps
srat$disease <- factor(ifelse(str_detect(srat$sample, 'Healthy'), 'Healthy', 'Silicosis'))
srat[['RNA']] <- split(srat[['RNA']], f = srat$disease)
srat <- srat %>%
  SCTransform() %>%
  RunPCA() %>%
  RunUMAP(dims = 1:30)

# Plot the UMAP before integration
preplot <- DimPlot(srat, reduction = 'umap', group.by = c('disease')) +
  labs(title = 'Disease: Pre-Integration')
ggsave(here('figures', '02_BatchCorrection', 'disease_preintegration.pdf'),
       preplot, width = 20, height = 18, units = 'cm')

# Run Seurat CCA Integration
srat <- IntegrateLayers(srat,
                        method = CCAIntegration,
                        normalization.method = 'SCT',
                        k.anchor = 5,
                        new.reduction = 'integrated_cca')

# Calculate UMAP on integrated data
srat <- RunUMAP(srat, dims = 1:30, reduction = 'integrated_cca', reduction.name = 'umap_cca')

# Replot the UMAP after integration
postplot <- DimPlot(srat, reduction = 'umap_cca', group.by = 'disease', split.by = 'disease')
ggsave(here('figures', '02_BatchCorrection', 'CCA_integration_UMAP.pdf'),
       p, width = 18, height = 10, units = 'cm')

# Remove the previous clustering
foreach(i = seq(0.5, 5, 0.5)) %do% {
  srat@meta.data[paste0('SCT_snn_res.', i)] <- NULL
}

# Find neighbours and clusters
srat <- FindNeighbors(srat, reduction = 'integrated_cca', dims = 1:30)
srat <- FindClusters(srat, resolution = seq(0.5, 2, 0.5))

# Plot each resolution to determine an appropriate level for annotation
cluster_res_plots <- foreach(i = seq(0.5, 2, 0.5)) %do% {
  DimPlot(srat, group.by = paste0('SCT_snn_res.', i), reduction = 'umap_cca', label = TRUE, label.size = 2) +
    theme_pubr(base_size = 6, legend = 'none')
}
ggsave(here('figures', '02_BatchCorrection', 'CCA_cluster_resolution_plots.png'),
       ggarrange(plotlist = cluster_res_plots, nrow = 2, ncol = 2),
       width = 14, height = 12, units = 'cm')

# Set the identities to resolution 1
Idents(srat) <- 'SCT_snn_res.1'

# Rejoin the layers
srat[['RNA']] <- JoinLayers(srat[['RNA']])

# Prepare Seurat for differential expression, and save Seurat object
srat <- PrepSCTFindMarkers(srat)
saveRDS(srat, here('output', '02_BatchCorrection', 'srat_step5_cca.rds'))
```

#### Cluster annotation using marker genes

A manual approach was taken to annotate cell clusters to ensure accuracy and concordance with established cell types and existing marker gene databases (e.g. [PanglaoDB](https://panglaodb.se/)), while allowing for identification of specific subsets, e.g. SPP1-hi monocyte-like macrophages.

A cluster marker list was generated from the output of the Seurat `FindAllMarkers` function, which was used alongside specific pair-wise cluster comparisons (`FindMarkers`) where required for differentiating cell types. Canonical marker gene expression localisation was inspected using the Seurat `FeaturePlot` and `VolcPlot` functions.

```R
# Retrieve Seurat object
srat <- readRDS(here('output', '02_BatchCorrection', 'srat_step5_cca.rds'))

# Find all cluster markers and save to disk
cluster_markers <- FindAllMarkers(srat, assay = 'SCT', logfc.threshold = 1, min.pct = 0.25)
saveRDS(cluster_markers, here('output', '03_ClusterInspection', 'cluster_markers.rds'))

# Recover cluster marker genes and separate into a list by cluster ID
# Include a "diff" column to determine uniqueness of given markers
cluster_markers <- readRDS(here('output', '03_ClusterInspection', 'cluster_markers.rds'))

cluster_markers_list <- cluster_markers %>%
  arrange(cluster) %>%
  mutate(diff = pct.1 - pct.2) %>%
  filter(!str_detect(gene, 'ENSG|LINC')) %>%
  group_by(cluster) %>%
  group_split()
names(cluster_markers_list) <- foreach(i = 1:length(cluster_markers_list), .combine = 'c') %do% {
  paste0('cluster_', cluster_markers_list[[i]]$cluster[1])
}

###
# Use Seurat expression plots (of canonical marker genes), marker databases such
# as PanglaoDB, and cluster pair-wise comparisons with FindMarkers() here 
# to help with cell cluster annotation alongside the cluster markers list
###

# Prepare manual annotations for Seurat object from marker genes
# CSV file contains cluster ID, and both specific and broad annotations
# e.g. specific: SPP1-hi MLM, broad: Macrophage
srat_ident <- data.frame(cluster = Idents(srat))
srat_ident_anno <- readr::read_csv(here('output', '03_ClusterInspection', 'srat_ident_anno.csv'), col_types = 'fff')
srat_ident_manual <- srat_ident %>%
  left_join(srat_ident_anno, by = 'cluster')

# Add manual annotations to Seurat object
srat$annotation_specific <- srat_ident_manual$annotation_specific
srat$annotation_broad <- srat_ident_manual$annotation_broad

# Save annotated Seurat object
saveRDS(srat, here('output', '04_CleanData', 'srat_cca_annotated.rds'))
```

### Exploratory analyses

#### Disease distribution of cell clusters

Code below determines the proportions for each cell type originating from either healthy or silicosis samples to visually inspect distribution shifts. The example shown is for human myeloid cells, but the approach is the same for the mouse data.

```R
# Recover Seurat object (subset for myeloid cells)
srat <- readRDS(here('output', '04_CleanData', 'srat_myeloid.rds'))

# Extract cell information
srat_cells <- srat@meta.data

# Determine number of cells per cluster when split by disease
cluster_disease_summary <- srat_cells %>%
  group_by(annotation_specific, disease) %>%
  summarise(n = n()) %>%
  ungroup() %>%
  group_by(annotation_specific) %>%
  mutate(percent = n / sum(n) * 100) %>%
  arrange(disease, desc(percent)) %>%
  ungroup() %>%
  mutate(annotation_specific = factor(annotation_specific,
                                      levels = unique(annotation_specific)))

# Plot the distribution for each cluster
(dist_p <- ggplot(cluster_disease_summary, aes(x = annotation_specific, y = percent)) +
    geom_col(aes(fill = disease)) +
    scale_fill_manual(values = sili_cols, name = 'Disease') +
    geom_text(aes(label = n, group = disease),
              position = position_stack(vjust = 0.5),
              size = 2.5) +
    labs(title = 'Disease distribution for myeloid populations',
         x = 'Myeloid Cluster',
         y = 'Percentage (%)') +
    geom_hline(yintercept = 50, linetype = 2, alpha = 0.5) +
    theme_pubr(legend = 'right', base_size = 10, x.text.angle = 45) +
    theme(plot.margin = margin(2, 2, 2, 8, unit = 'mm')))
```

#### Donor distribution

Also of interest was identifying donor-level cell type distributions, and ensuring that a given cell type wasn't solely derived from a single sample.

```R
# Recover Seurat object (subset for myeloid cells)
srat <- readRDS(here('output', '04_CleanData', 'srat_myeloid.rds'))

# Extract cell information
srat_cells <- srat@meta.data

# Calculate proportions of cell types grouped by sample
cell_prop <- srat_meta %>%
  dplyr::select(sample, annotation_specific, disease) %>%
  group_by(disease, sample, annotation_specific) %>%
  summarise(n = n()) %>%
  group_by(sample) %>%
  mutate(totals = sum(n)) %>%
  mutate(prop = n / totals * 100) %>%
  mutate(annotation_specific = factor(annotation_specific,
                                      levels = c('SPP1-hi MLM', 'IL1B-hi MLM', 'CCL2-hi MLM',
                                                 'MLM', 'cDC2', 'cDC1', 'Migratory DC',
                                                 'MT1F-hi AM', 'CCL24-hi AM', 'IFI27-hi AM',
                                                 'AM')))

# Generate a plot of proportions of all cell types by patient
px_cell_proportions_all <- ggplot(cell_prop, aes(x = sample, y = prop)) +
  geom_col(aes(fill = annotation_specific), position = 'stack') +
  scale_fill_manual(values = myeloid_cols) +
  facet_grid(cols = vars(disease), scales = 'free', space = 'free') +
  theme_pubr(legend = 'right', base_size = 8, x.text.angle = 45)

# Subset for key cell types to enhance plotting resolution
cell_prop_sub <- cell_prop %>%
  filter(annotation_specific %in% c('SPP1-hi MLM', 'IL1B-hi MLM', 'CCL2-hi MLM', 'MLM')) %>%
  mutate(sample = factor(sample, levels = c('H1', 'H2', 'H3', 'H4',
                                            'H5', 'H6', 'H7', 'H8',
                                            'S1', 'S2', 'S3', 'S4')))

# Generate a plot of proportions of key cell types by patient
px_cell_proportions_key <- ggplot(cell_prop_sub, aes(x = sample, y = prop)) +
  geom_col(aes(fill = annotation_specific)) +
  scale_fill_manual(values = myeloid_cols) +
  geom_text(aes(label = n), size = 3) +
  facet_grid(rows = vars(annotation_specific),
             cols = vars(disease),
             scales = 'free', space = 'free') +
  theme_pubr(legend = 'right', base_size = 8, x.text.angle = 45)
```

#### Cell cluster hierarchical clustering

Hierarchical clustering of cell clusters was performed to explore whether monocyte-like macrophages clustered together or separately from true FABP4<sup>+</sup> alveolar macrophages. The absence of classical monocytes in human BAL samples precluded confident assignment of clusters as *monocyte-derived macrophages*, so this was used as a proxy for highlighting their distinct clustering.

```R
# Recover Seurat object (subset for myeloid cells)
srat <- readRDS(here('output', '04_CleanData', 'srat_myeloid.rds'))
Idents(srat) <- 'annotation_specific'

# Calculate average gene expression per cluster
cluster_averages <- AggregateExpression(srat, return.seurat = TRUE)

# Extract the data matrix for clustering
data_matrix <- GetAssayData(cluster_averages, assay = 'SCT')

# Compute distance matrix
dist_matrix <- dist(t(data_matrix))

# Perform hierarchical clustering
hc <- hclust(dist_matrix, method = 'ward.D2')
cluster_order <- hc$order
cluster_names <- levels(Idents(srat))
cluster_names_ordered <- cluster_names[cluster_order]

# Prepare dendrogram data for plotting and assign labels
dendro_data <- ggdendro::dendro_data(hc)
dendro_data$labels$label <- cluster_names_ordered

# Generate dendrogram plot
(dendrogram <- ggplot(dendro_data) +
    geom_segment(data = dendro_data$segments, aes(x = x, y = y, xend = xend, yend = yend)) +
    scale_x_continuous(breaks = dendro_data$labels$x, labels = dendro_data$labels$label) +
    theme_pubr(x.text.angle = 45, base_size = 8) +
    labs(title = 'Hierarchical Ward D2 clustering',
         x = 'Clusters',
         y = 'Height'))
```

#### Dot plot of marker genes

The dot plots shown in the manuscript were generated simply using the Seurat `DotPlot` function, and code is shown here for completeness.

```R
# Recover Seurat object (subset for myeloid cells)
srat <- readRDS(here('output', '04_CleanData', 'srat_myeloid.rds'))

# Define the markers to use for the dotplot (e.g. for human myeloid cells)
dp_markers <- list('MLM' = c('VCAN', 'FCN1', 'CD300E', 'CSF3R'),
                   'CCL2-hi MLM' = c('CCL2', 'EMP1', 'MERTK', 'FPR3'),
                   'IL1B-hi MLM' = c('IL1B', 'IL1A', 'CXCL8', 'CCL20'),
                   'SPP1-hi MLM' = c('SPP1', 'CHI3L1', 'CHIT1', 'CSF1'),
                   'MT1F-hi AM' = c('MT1F', 'MT1E', 'MT1G', 'MT2A'),
                   'CCL24-hi AM' = c('CCL24', 'AQP3', 'CD101', 'EGR2'),
                   'IFI27-hi AM' = c('IFI27', 'ISG15', 'IFIT1', 'FBN1'),
                   'AM' = c('FABP4', 'ITGAE', 'ZNF589', 'MCF2L2'),
                   'cDC2' = c('CD1A', 'CD1C', 'FCER1A', 'CLEC10A'),
                   'cDC1' = c('CLEC9A', 'XCR1', 'BATF3', 'IRF8'),
                   'Migratory DC' = c('CCR7', 'LAMP3', 'FSCN1', 'IRF4'))

# Unlist to extract a character vector of marker genes
dp_markers_c <- unlist(dp_markers)

# Factorise annotations to ensure desired cluster ordering from above
srat$annotation_specific <- factor(srat$annotation_specific,
                                   levels = names(dp_markers))
Idents(srat) <- 'annotation_specific'

# Generate the dotplot
dp <- DotPlot(srat, features = rev(as.character(dp_markers_c))) +
  scale_color_gradient2(low = '#448c82', mid = '#f0ebd7', high ='#c35e35', 
                        name = 'Average Expression') +
  coord_flip() +
  theme_pubr(legend = 'right', x.text.angle = 45, base_size = 10) +
  labs(title = 'Myeloid Clusters - Top Markers',
       x = 'Gene',
       y = 'Myeloid Cluster')
```

#### Heatmap of marker gene expression for clusters of interest

The expression of marker genes for key clusters of interest was generating to visually inspect the degree of uniqueness for a given group of genes across cell types. For example, the SPP1-hi monocyte-like macrophage population had a particularly large set of distinct genes expressed that were lowly expressed/absent from other clusters.

Given there were too many genes in the heatmap to show all visually, genes of interest were specified and included in the heatmap plot.

```R
# Recover Seurat object (subset for myeloid cells)
srat <- readRDS(here('output', '04_CleanData', 'srat_myeloid.rds'))

# Find all marker genes
options(future.globals.maxSize = 8000 * 1024^2)
cluster_markers <- FindAllMarkers(srat, assay = 'SCT', logfc.threshold = 1, min.pct = 0.25)

# Separate cluster markers into a list by cluster ID
# Include a "diff" column to determine uniqueness of given markers
cluster_markers_list <- cluster_markers %>%
  arrange(cluster) %>%
  mutate(diff = pct.1 - pct.2) %>%
  filter(!str_detect(gene, 'ENSG|LINC')) %>%
  group_by(cluster) %>%
  group_split()

# Ensure data.frame type and order rows by descending "diff"
cluster_markers_list <- foreach(i = seq_along(cluster_markers_list)) %do% {
  return(data.frame(cluster_markers_list[[i]]) %>%
           arrange(desc(diff)))
}

# Name the elements in the list by cluster name and save to disk
names(cluster_markers_list) <- foreach(i = 1:length(cluster_markers_list), .combine = 'c') %do% {
  cluster_markers_list[[i]]$cluster[1]
}
saveRDS(cluster_markers_list, here('output', '04_CleanData', 'cluster_markers_list_myeloid.rds'))

# Choose genes of interest and combine into a character vector
GOI <- list('IL1B-hi M1 MoDM' = c('IL1B', 'IL18', 'NLRP3', 'RELB', 'TNF', 'IL6', 'PTGS2',
                                  'IRF1', 'IFNGR2', 'SOCS3', 'NFKBIA', 'TNFAIP3'),
            'SPP1-hi M2 MoDM' = c('SPP1', 'CSF1', 'MMP2', 'MMP14', 'COL6A1', 'SERPINE1', 
                                  'SCARB1', 'CTSK', 'CCL3', 'CXCL8', 'CHI3L1', 'CHIT1'),
            'CCL2-hi M1 MoDM' = c('CCL2', 'CCL3', 'CSF1R', 'CCR1', 'CXCL8', 'CCR5',
                                  'FGL2', 'ICAM1', 'VEGFA', 'HIF1A'))

key_markers <- sort(unique(foreach(i = seq_along(GOI), .combine = 'c') %do% {
  return(GOI[[i]])
}))

# Identify all increased marker genes > 0.5 log2FC for clusters of interest
# Clusters of interest specified by names of the GOI list
cluster_marker_genes <- sort(unique(foreach(i = names(GOI), .combine = 'c') %do% {
  markers <- cluster_markers_list[[i]] %>%
    filter(avg_log2FC > 0.5) %>%
    pull(gene)
}))

# Extract scaled counts data via a DotPlot call to the Seurat object
temp_data <- DotPlot(srat, features = cluster_marker_genes)
cluster_mat <- temp_data$data %>%
  dplyr::select(features.plot, id, avg.exp.scaled) %>%
  pivot_wider(values_from = 'avg.exp.scaled', names_from = 'id') %>%
  dplyr::select(features.plot, `SPP1-hi MLM`, `IL1B-hi MLM`,
                `CCL2-hi MLM`, `AM`,
                `MLM`, cDC2, cDC1, `Migratory DC`) %>%
  column_to_rownames(var = 'features.plot') %>%
  na.omit()

# Apply Optimal Leaf Ordering (OLO) for rows
row_dist <- dist(cluster_mat, method = "euclidean")
row_order <- seriate(row_dist, method = "OLO_ward")

ordered_row_indices <- get_order(row_order)

cluster_mat <- cluster_mat[ordered_row_indices, ]

# Prepare heatmap annotation
ha <- rowAnnotation(foo = anno_mark(at = c(which(rownames(cluster_mat) %in% key_markers)),
                                    labels = rownames(cluster_mat)[which(rownames(cluster_mat) %in% key_markers)],
                                    link_gp = gpar(colour = 'black', lwd = 1),
                                    labels_gp = gpar(fontsize = 6)))

# Define column ordering to keep similar cell types together
col_order <- c('Migratory DC', 'cDC1', 'cDC2', 'AM', 'MLM', 'CCL2-hi MLM',
               'IL1B-hi MLM', 'SPP1-hi MLM')

# Create heatmap
hm <- Heatmap(cluster_mat %>% as.matrix(),
              col = colorRampPalette(c("#448c82", "#f0ebd7","#c35e35"))(100),
              show_row_names = FALSE, 
              name = "Scaled\nRelative\nExpression",
              row_dend_gp = gpar(lwd = 1), 
              column_dend_gp = gpar(lwd = 1),
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              row_order = rownames(cluster_mat),
              column_order = col_order,
              right_annotation = ha)
```

#### Disease differential genes within a cell cluster

In the mouse scRNA-seq dataset, we were interested in what genes were differentially expressed between health and silicosis in the alveolar type 2 (AT2) epithelial cell cluster.

We used the Seurat `FindMarkers` function to identify differential genes between the two groups, identified significantly differential genes, and plotted these using the average expression by group, i.e. average healthy expression on the x-axis, and average silicosis expression on the y-axis.

```R
# Retrieve mouse epithelial cell data
srat_epi <- readRDS(here('input', '04_CleanData', 'srat_mouse_epithelium.rds'))
Idents(srat_epi) <- 'annotation_specific'

# Subset for AT2 cells, and set identities to disease group
srat_AT2 <- subset(srat_epi, annotation_specific == 'AT2')
Idents(srat_AT2) <- 'disease'

# Determine DE genes
AT2_deg <- FindMarkers(srat_AT2, group.by = 'disease', ident.1 = 'Silicosis', ident.2 = 'Healthy',
                       min.pct = 0, logfc.threshold = 0) %>%
  rownames_to_column(var = 'gene')

# Aggregate expression
avg_expr <- data.frame(log1p(AggregateExpression(srat_AT2)$SCT)) %>%
  rownames_to_column(var = 'gene')
AT2_agg_expr <- merge(avg_expr, AT2_deg, by = 'gene', all = TRUE)

# Filter for significance and minimum logFC thresholds
AT2_agg_expr <- AT2_agg_expr %>%
  mutate(direction = factor(case_when(
    avg_log2FC > 0.5 & p_val_adj < 1e-10 ~ 'Silicosis',
    avg_log2FC < -0.5 & p_val_adj < 1e-10 ~ 'Healthy',
    .default = 'NS'
  )))

# Plot the 2D average expression
# x-axis = average healthy expression; y-axis = average silicosis expression
AT2_deg_plot <- ggplot(AT2_agg_expr, aes(x = Control, y = Silicosis)) +
  geom_point(aes(colour = direction)) +
  coord_fixed() +
  scale_colour_manual(values = sili_cols, name = 'Direction') +
  geom_label_repel(aes(label = gene, fill = direction),
                   point.padding = 0, box.padding = 0.4, size = 3.5,
                   max.overlaps = 50, segment.curvature = 0.2) +
  scale_fill_manual(values = sili_cols, name = 'Direction') +
  theme_pubr(legend = 'right', base_size = 8)
```

### Slingshot pseudotime trajectory analysis

#### Run Slingshot

Slingshot was utilised to infer trajectories from the common monocyte-like macrophage (MLM) cluster to both SPP1-hi MLM and IL1B-hi MLM populations.

```R
# Recover Seurat object (subset for myeloid cells)
srat <- readRDS(here('output', '04_CleanData', 'srat_myeloid.rds'))
Idents(srat) <- 'annotation_specific'

# Filter for only MLM clusters
srat_mono <- subset(srat, annotation_specific %in% c('Classical Monocyte', 'CCL2-hi MLM',
                                                     'IL1B-hi MLM', 'SPP1-hi MLM'))

# Filter for only the Silicosis samples
srat_mono <- subset(srat_mono, disease == 'Silicosis')

# Convert data to SingleCellExperiment
# DietSeurat run to reduce object size and unnecessary reductions etc.
srat_mono_v2 <- DietSeurat(srat_mono, assays = 'SCT', graphs = 'umap_cca')
sce_mono <- as.SingleCellExperiment(srat_mono_v2)

# Run Slingshot
sce_mono <- slingshot(sce_mono,
                      clusterLabels = 'annotation_specific',
                      reducedDim = 'UMAP_CCA',
                      start.clus = 'Classical Monocyte',
                      end.clus = c('IL1B-hi MLM', 'SPP1-hi MLM'))
saveRDS(sce_mono, here('output', '05_Slingshot', 'sce_mono.rds'))
```

Data from the UMAP embedding was then extracted alongside the Slingshot pseudotime values.

```R
# Recover Slingshot SingleCellExperiment data
sce_mono <- readRDS(here('output', '05_Slingshot', 'sce_mono.rds'))

# Prepare data containing the UMAP_CCA and pseudotime variables
# Data is split into a list to separate the two trajectories
slingshot_df <- data.frame(umapcca_1 = reducedDims(sce_mono)$UMAP_CCA[,1],
                           umapcca_2 = reducedDims(sce_mono)$UMAP_CCA[,2],
                           IL1B = sce_mono$slingPseudotime_1,
                           SPP1 = sce_mono$slingPseudotime_2) %>%
  pivot_longer(cols = c(IL1B, SPP1), names_to = 'cluster') %>%
  filter(!is.na(value)) %>%
  group_by(cluster) %>%
  group_split()
names(slingshot_df) <- c('IL1B-hi MLM', 'SPP1-hi MLM')

# Prepare data containing the curves
slingshot_curves <- list('IL1B-hi MLM' = SlingshotDataSet(sce_mono)@curves[[1]]$s,
                         'SPP1-hi MLM' = SlingshotDataSet(sce_mono)@curves[[2]]$s)

# Generate UMAP trajectory plots coloured by pseudotime values
slingshot_traj_plots <- foreach(i = c('IL1B-hi MLM', 'SPP1-hi MLM')) %do% {
  umap_df <- slingshot_df[[i]]
  curve_df <- slingshot_curves[[i]]
  ggplot(umap_df, aes(x = umapcca_1, y = umapcca_2)) +
    geom_point(aes(colour = value)) +
    geom_path(data = curve_df) +
    scale_color_distiller(palette = 'Spectral', direction = 1, name = 'Pseudotime') +
    theme_pubr(legend = 'right') +
    labs(title = i)
}

# Add pseudotime values back to the original Seurat object
srat_mono$pseudotime_il1b <- sce_mono$slingPseudotime_1
srat_mono$pseudotime_spp1 <- sce_mono$slingPseudotime_2
```

#### Identifying temporally-dynamic genes

After running slingshot, we are often interested in finding genes that change their expression over the course of development. We will demonstrate this type of analysis using the tradeSeq package [(Van den Berge et al. 2020)](https://statomics.github.io/tradeSeq/index.html). See their tutorial for more details.

For each gene, we  fit a general additive model (GAM) using a negative binomial noise distribution to model the (potentially nonlinear) relationshipships between gene expression and pseudotime. We will then test for significant associations between expression and pseudotime using the associationTest.

```R
# Recover sce_mono dataset from above
sce_mono <- readRDS(here('output', '05_Slingshot', 'sce_mono.rds'))

# Determine optimal number of knots for GAM modelling
icMat <- evaluateK(sce_mono, k = 3:10, nGenes = 200, plot = TRUE, verbose = TRUE)
saveRDS(icMat, here('output', '05_Slingshot', 'sce_mono_evaluateK.rds'))

# Fit the negative binomial GAM
sce_mono <- tradeSeq::fitGAM(sce_mono,
                             verbose = TRUE,
                             nknots = 5)
saveRDS(sce_mono, here('output', '05_Slingshot', 'sce_mono_fitGAM.rds'))
```

The next step involves checking whether gene expression is associated with a particular lineage. The statistical test performed here, implemented in the `associationTest` function, is testing the null hypothesis that all smoother coefficients are equal to each other. This can be interpreted as testing whether the average gene expression is significantly changing along pseudotime.

We reformat the association test results to ensure the familiar cluster names are used instead of numbers. Data was corrected for multiple testing using Benjamini-Hochberg correction, followed by filtering for only highly significant associations.

```R
# Recover negative binomial GAM fitted SCE
sce_mono <- readRDS(here('output', '05_Slingshot', 'sce_mono_fitGAM.rds'))

# Run lineage association testing
assoRes <- associationTest(sce_mono, lineages = TRUE)

# Reformat data by lineage
assoRes_lin <- assoRes %>%
  rownames_to_column(var = 'gene') %>%
  pivot_longer(cols = contains(c('wald', 'df', 'pvalue'))) %>%
  mutate(lineage = case_when(
    name %in% c('waldStat', 'df', 'pvalue') ~ 'global',
    name %in% c('waldStat_1', 'df_1', 'pvalue_1') ~ 'IL1B-hi MLM',
    name %in% c('waldStat_2', 'df_2', 'pvalue_2') ~ 'SPP1-hi MLM'
  )) %>%
  mutate(name = case_when(
    str_detect(name, 'waldStat') ~ 'waldStat',
    str_detect(name, 'df') ~ 'df',
    str_detect(name, 'pvalue') ~ 'pvalue'
  )) %>%
  pivot_wider(names_from = 'name', values_from = 'value') %>%
  filter(!is.na(pvalue)) %>%
  adjust_pvalue(p.col = 'pvalue', output.col = 'p_adj', method = 'BH')
saveRDS(assoRes_lin, here('output', '05_Slingshot', 'assoRes_lineage.rds'))

# Filter for highly significant associations
assoRes_lin_signif <- assoRes_lin %>%
  filter(p_adj < 1e-10) %>%
  group_by(lineage) %>%
  group_split()

# Order the values by decreasing Wald statistics
assoRes_lin_signif <- foreach(i = seq_along(assoRes_lin_signif)) %do% {
  assoRes_lin_signif[[i]] %>%
    arrange(desc(waldStat))
}
names(assoRes_lin_signif) <- foreach(i = seq_along(assoRes_lin_signif)) %do% {
  return(assoRes_lin_signif[[i]]$lineage[1])
}
saveRDS(assoRes_lin_signif, here('output', '05_Slingshot', 'assoRes_lineage_sig_split.rds'))
```

#### Clustering by expression pattern

tradeSeq provides the functionality to cluster genes according to their expression pattern along the lineages with the `clusterExpressionPatterns` function. A number of equally spaced points for every lineage are selected to perform the clustering, and the number of points can be selected with the nPoints argument. The genes argument specifies which genes you want to cluster (e.g., all genes with differential expression patterns). Here, we use 200 points along each lineage to cluster the first 40 genes in the dataset. The clustering itself occurs by the `clusterExperiment` package (Risso et al. 2018), hence the user may select any clustering algorithm that’s built into that package, or custom clustering algorithms implemented by the user. For a list of built-in clustering algorithms within `clusterExperiment`, run `clusterExperiment::listBuiltInFunctions()` on the command line.

```R
# Recover negative binomial GAM fitted SCE
sce_mono <- readRDS(here('output', '05_Slingshot', 'sce_mono_fitGAM.rds'))

# Recover significant GAM results
assoRes_lin <- readRDS(here('output', '5_Slingshot', 'assoRes_lineage.rds'))
sig_genes <- assoRes_lin %>%
  filter(p_adj < 1e-30) %>%
  pull(gene) %>%
  unique()

# Extract fitted values
fitted_values <- t(predictCells(models = sce_mono, gene = sig_genes))

# Cluster using RSEC
nPointsClus <- 200
clusPat <- clusterExpressionPatterns(sce_mono, 
                                     nPointsClus, 
                                     genes = sig_genes,
                                     minSizes = 10,
                                     nReducedDims = 10, 
                                     clusterFunction = 'pam', 
                                     ncores = 24)
saveRDS(clusPat, here('output', '05_Slingshot', 'cluster_expr_patterns_pam.rds'))
```

#### Seurat-based trajectory clustering

We can incorporate the convenient data structure from the `clusterExpressionPatterns` function output above, and cluster using a Seurat-based approach to identify genes with similar expression patterns over pseudotime for each trajectory.

To avoid repetition, we show below an example using the trajectory from MLM to SPP1-hi MLM. The same approach was used for IL1B-hi MLM.

```R
# Recover negative binomial GAM fitted SCE
sce_mono <- readRDS(here('output', '05_Slingshot', 'sce_mono_fitGAM.rds'))

# Recover significant GAM results for each lineage
assoRes_lin <- readRDS(here('output', '5_Slingshot', 'assoRes_lineage.rds'))
sig_genes <- assoRes_lin %>%
  filter(p_adj < 1e-10) %>%
  pull(gene) %>%
  unique()
spp1_sig_genes <- assoRes_lin %>%
  filter(p_adj < 1e-10) %>%
  filter(lineage == 'SPP1-hi MoDM')

# Recover cluster pattern data from tradeSeq function
clusPat <- readRDS(here('output', '05_Slingshot', 'cluster_expr_patterns_pam.rds'))

# Extract fitted values ("l2" was the lineage for SPP1-hi MLMs)
fitted_values <- clusPat$yhatScaled
spp1_fitted <- t(fitted_values[, str_detect(colnames(fitted_values), 'l2')])

# Construct Seurat objects using the fitted expression data
spp1_cluster <- CreateSeuratObject(counts = spp1_fitted)
spp1_cluster <- SetAssayData(spp1_cluster, assay = 'RNA', layer = 'scale.data', new.data = spp1_fitted)
spp1_cluster <- spp1_cluster %>%
  RunPCA(features = rownames(spp1_cluster)) %>%
  FindNeighbors(dims = 1:20) %>%
  FindClusters(resolution = 1)

# Add the cluster information back to the fitted data
spp1_fitted_clust <- data.frame(t(spp1_fitted)) %>%
  mutate(Cluster = spp1_cluster$RNA_snn_res.1)

# Plot clustered gene expression trajectories
spp1_plot_data <- spp1_fitted_clust %>%
  rownames_to_column(var = 'gene') %>%
  pivot_longer(cols = where(is.numeric)) %>% # i.e. except cluster
  mutate(pseudotime = as.numeric(gsub('T', '', name))) %>%
  dplyr::select(-name)

# Calculate mean values by pseudotime for each cluster
mean_data <- spp1_plot_data %>%
  group_by(Cluster, pseudotime) %>%
  summarise(mean_value = mean(value), .groups = "drop")

# Plot clustered expression pseudotime trajectories
clustered_exp_traj <- ggplot(spp1_plot_data, aes(x = pseudotime, y = value, group = Cluster)) +
  geom_line(alpha = 0.3) + # Make individual lines fainter
  geom_line(data = mean_data, aes(y = mean_value), size = 1.2, color = 'darkblue') + # Add thicker mean lines
  facet_wrap(~Cluster, ncol = 4) +
  labs(title = 'SPP1 gene expression patterns',
       x = 'Pseudotime',
       y = 'Scaled Relative Expression') +
  theme_pubr(base_size = 8)
```

#### Heatmap of expression patterns

Clustered expression patterns can then be used to generate a heatmap to visualise changes over pseudotime. Once again, the example below is for the SPP1-hi MLM pseudotime trajectories, as per the manuscript.

```R
# Reframe data for heatmap generation
# Data was in long format, but we need a wide matrix for the heatmap
spp1_hm_data <- spp1_plot_data %>%
  pivot_wider(names_from = 'pseudotime', values_from = 'value') %>%
  column_to_rownames(var = 'gene') %>%
  arrange(Cluster)

# Find the mean expression for a given cluster
spp1_cluster_order <- spp1_hm_data %>%
  group_by(Cluster) %>%
  summarise(across(where(is.numeric), mean)) %>%
  mutate(Cluster = paste0('C', Cluster)) %>%
  column_to_rownames(var = 'Cluster')

# Determine the optimum cluster ordering using OLO Ward seriation
row_dist <- dist(spp1_cluster_order, method = 'euclidean')
row_order <- get_order(seriate(row_dist, method = 'OLO_ward'))

spp1_cluster_order <- spp1_cluster_order[row_order,] %>%
  rownames_to_column(var = 'Cluster') %>%
  mutate(Cluster = gsub('C', '', Cluster))

# Reorder the original heatmap data.frame using the OLO cluster order
# This will group genes within the same expression pattern together
spp1_hm_data <- spp1_hm_data %>%
  mutate(Cluster = factor(Cluster, levels = spp1_cluster_order$Cluster))
spp1_hm_data <- spp1_hm_data[rev(order(spp1_hm_data$Cluster)),]

# Prepare heatmap elements: column and row annotations
colAnn <- HeatmapAnnotation(df = data.frame(Pseudotime = as.numeric(colnames(spp1_hm_data)[-1])))
leftAnn <- rowAnnotation(Cluster = spp1_hm_data$Cluster,
                         show_annotation_name = TRUE)

# Set up colours
col_fun <- colorRamp2(c(-4, -2, 0, 2, 4), 
                      colors = c('#31645d', '#448c82', '#f0ebd7', '#c35e35', '#954828'))

# Generate the heatmap
spp1_traj_hm <- Heatmap(as.matrix(spp1_hm_data[,-1]),
              name = 'Scaled\nRelative\nExpression',
              col = col_fun,
              border = FALSE,
              row_order = rownames(spp1_hm_data[,-1]),
              column_order = colnames(spp1_hm_data[,-1]),
              show_row_names = FALSE,
              show_column_names = FALSE,
              top_annotation = colAnn,
              left_annotation = leftAnn,
              use_raster = FALSE)
```

### Mapping human signatures to mouse scRNA-seq

To map human cell cluster signatures to the mouse data, we took advantage of Seurat's `AddModuleScore` function, and replotted UMAPs using `FeaturePlot` and the module scores instead of a gene.

```R
# Retrieve mouse myeloid data
srat_myeloid <- readRDS(here('input', '04_CleanData', 'srat_mouse_myeloid.rds'))
Idents(srat_myeloid) <- 'annotation_specific'
keep <- c('cDC1', 'cDC2', 'cMono', 'IM', 'Mature DC', 'MoAM', 'ncMono', 'pDC')
srat_myeloid_sub <- subset(srat_myeloid, annotation_specific %in% keep)

# Retrieve human myeloid cluster markers
human_myeloid_markers <- readRDS(here('output', '04_CleanData', 'cluster_markers_list_myeloid.rds'))

# Identify and keep marker genes from the clusters of interest (COI)
# Convert genes from human to mouse using NicheNet function
COI <- c('CCL2-hi MLDM', 'IL1B-hi MLM', 'SPP1-hi MLM')
human_marker_genesets <- foreach(i = COI) %do% {
  df <- human_myeloid_markers[[i]] %>%
    filter(avg_log2FC > 0.5) %>%
    mutate(gene_mouse = nichenetr::convert_human_to_mouse_symbols(gene)) %>%
    pull(gene_mouse)
  return(df)
}; names(human_marker_genesets) <- COI

# Add module scores for the different marker gene sets
srat_myeloid_sub <- AddModuleScore(srat_myeloid_sub, 
                                   features = human_marker_genesets,
                                   nbin = 10)

# Plot marker gene sets module score UMAPs
srat_human_marker_plots <- foreach(i = c('Cluster1', 'Cluster2', 'Cluster3')) %do% {
  cluster <- case_when(
    i == 'Cluster1' ~ 'CCL2-hi MLM',
    i == 'Cluster2' ~ 'IL1B-hi MLM',
    i == 'Cluster3' ~ 'SPP1-hi MLM'
  )
  FeaturePlot(srat_myeloid_sub, feature = i) +
    scale_colour_gradientn(colours = c('#31645d', '#448c82', '#f0ebd7', '#c35e35', '#954828')) +
    theme_pubr(legend = 'right', base_size = 8) +
    labs(title = cluster,
         x = 'UMAP 1',
         y = 'UMAP 2')
}
```

### Assessment of disease-relevant cell types via Augur

*To write...*

### Upstream regulator analysis (NicheNet)

*To write...*