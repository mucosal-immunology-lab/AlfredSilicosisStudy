# Define a function to run scTransform and find clusters
normalise_and_cluster <- function(srat, PCA_dims = 1:30, cluster_resolution = seq(0.5, 5, 0.5),
                                  output_file) {
  # Check that required values are numeric
  if (!(class(PCA_dims)) == 'integer') { stop('PCA_dims should be a sequence of integer values.') }
  if (!(class(cluster_resolution)) == 'numeric') { stop('cluster_resolution should be a numeric vector.') }
  # Run SCTransform on the data if missing
  if (is.null(srat@assays[['SCT']])) {
    srat <- SCTransform(srat)
  }
  if (!DefaultAssay(srat) == 'SCT') {
    DefaultAssay(srat) <- 'SCT'
  }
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