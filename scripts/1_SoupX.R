# Define a function to run SoupX free mRNA contamination estimation calculations
soupX_correction <- function(export_directory, data_option = 'GeneFull_Ex50pAS', PCA_dims = 1:30) {
  # List all the samples in the export files folder
  samples <- list.dirs(export_directory, full.names = FALSE, recursive = FALSE)
  # Loop through the samples to perform SoupX removal of ambient RNA
  for (sample in samples) {
    # Read in the filtered matrix (putative cells) and raw matrix (with empty droplets, a.k.a. 'soup')
    filt_matrix <- Read10X(here(export_directory, sample, data_option, 'filtered'))
    raw_matrix <- Read10X(here(export_directory, sample, data_option, 'raw'))
    # Create a Seurat object from the sparse matrix
    srat <- CreateSeuratObject(counts = filt_matrix)
    # Create the 'SoupChannel' needed by SoupX
    soup_channel <- SoupChannel(raw_matrix, filt_matrix)
    # Create the clusters (in order to define marker genes) required by SoupX
    srat <- SCTransform(srat, verbose = FALSE)
    srat <- RunPCA(srat, verbose = FALSE)
    srat <- RunUMAP(srat, dims = PCA_dims, verbose = FALSE)
    srat <- FindNeighbors(srat, dims = PCA_dims, verbose = FALSE)
    srat <- FindClusters(srat, verbose = TRUE)
    # Add clusters to setClusters; setDR is useful for visualisation
    meta <- srat@meta.data
    umap <- srat@reductions$umap@cell.embeddings
    soup_channel <- setClusters(soup_channel, setNames(meta$seurat_clusters, rownames(meta)))
    soup_channel <- setDR(soup_channel, umap)
    # With defined clusters, run main SoupX function, calculating ambient RNA profile
    # Genes with highest background expression are typically for ribosomal proteins
    soup_channel <- autoEstCont(soup_channel)
    # Use roundToInt to ensure you return an output integer matrix
    adj_matrix <- adjustCounts(soup_channel, roundToInt = TRUE)
    # Write the corrected read counts to the directory
    DropletUtils::write10xCounts(here(export_directory, sample, data_option, 'soupX_corrected'), adj_matrix)
    # Clear unused RAM
    gc()
  }
}