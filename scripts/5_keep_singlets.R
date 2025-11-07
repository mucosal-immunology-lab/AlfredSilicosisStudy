# Define a function to retain singlets only,
# and then re-normalise and process PCA, UMAP, and find clusters
keep_singlets <- function(srat, min_gene_count = 3, PCA_dims = 1:30, 
                          cluster_resolution = seq(0.5, 5, 0.5), output_file) {
  # Check that required values are numeric
  if (!(class(PCA_dims)) == 'integer') { stop('PCA_dims should be a sequence of integer values.') }
  if (!(class(cluster_resolution)) == 'numeric') { stop('cluster_resolution should be a numeric vector.') }
  # Filter for just the singlets
  srat <- subset(srat, subset = Doublets == 'Singlet')
  # Regenerate the Seurat object, filtering for at least 3 cells expressing a given gene
  counts <- GetAssayData(srat, layer = 'counts', assay = 'RNA')
  gene_filter <- rowSums(counts > 0) # check how many cells have non-zero expression for each gene
  gene_filter <- gene_filter > 3
  counts <- counts[gene_filter, ]
  srat <- CreateSeuratObject(counts = counts, meta.data = srat@meta.data)
  rm(list = setdiff(ls(), c('srat', 'PCA_dims', 'cluster_resolution', 'output_file')))
  gc()
  # Run SCTransform
  srat <- SCTransform(srat, assay = 'RNA')
  # Run the PCA, UMAP, and find clusters
  srat <- srat %>%
    RunPCA(npcs = max(PCA_dims)) %>%
    RunUMAP(dims = PCA_dims) %>%
    FindNeighbors(dims = PCA_dims) %>%
    FindClusters(resolution = cluster_resolution)
  # Save output
  if (!dir.exists(dirname(output_file))) {
    dir.create(dirname(output_file))
  }
  saveRDS(srat, output_file)
}