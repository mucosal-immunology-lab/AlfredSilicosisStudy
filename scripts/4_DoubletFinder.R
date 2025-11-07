# FYI:
# - srat_file_path: the location of the file from STEP2 (post-SoupX correction and basic QC)
# - library_ids: a string vector containing the names of the "sample" metadata variable that identifies different sequencing runs

# Define a function to parallelise the DoubletFinder process
run_DoubletFinder_per_library <- function(srat_file_path, output_file, library_ids, library_subset_var = 'sample', 
                                          resolution = 5, min_pc2 = NULL, project_name = 'scRNAseq', cores = 1) {
  # Ensure that the three critical elements are provided
  if (is.null(srat_file_path)) { stop('No Seurat object file path provided.') }
  if (is.null(output_file)) { stop('No output file path provided.') }
  if (is.null(library_ids)) {stop ('No library IDs provided.') }
  # Load required packages
  library(parallel)
  library(doParallel)
  library(here)
  library(readr)
  # Install/load DoubletFinder and scCustomize
  #remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
  #remotes::install_github(repo = "samuel-marsh/scCustomize")
  library(DoubletFinder)
  library(scCustomize)
  # Define the custom combining function for doParallel
  comb <- function(x, ...) {
    lapply(seq_along(x),
           function(i) c(x[[i]], lapply(list(...), function(y) y[[i]])))
  }
  # Define a function to run DoubletFinder on a single sample contained within a Seurat object
  DoubletFinder_single_library <- function(srat_file_path, seq_id, library_subset_var = 'sample', resolution = 5, min_pc2 = NULL) {
    # Set the seed
    set.seed(2024)
    # Load in the Seurat object
    srat <- readRDS(srat_file_path)
    cells_to_keep <- srat@meta.data[[library_subset_var]] == seq_id
    srat <- subset(srat, cells = Cells(srat)[cells_to_keep])
    # Pre-process Seurat object with SCTransform
    doublet_temp <- SCTransform(srat)
    doublet_temp <- RunPCA(doublet_temp)
    # Determine the number of significant principle components
    pca_stdev <- doublet_temp[['pca']]@stdev
    sum_pca_stdev <- sum(doublet_temp[['pca']]@stdev)
    percent_pca_stdev <- (pca_stdev / sum_pca_stdev) * 100
    cumulative <- cumsum(percent_pca_stdev)
    co1 <- which(cumulative > 90 & percent_pca_stdev < 5)[1]
    co2 <- sort(which((percent_pca_stdev[1:length(percent_pca_stdev) - 1] -
                         percent_pca_stdev[2:length(percent_pca_stdev)]) > 0.1),
                decreasing = TRUE)[1] + 1
    min_pc <- min(co1, co2)
    srat[['min_pc']] <- min_pc
    if (is.null(min_pc2)) { min_pc2 <- min_pc }
    # Continue processing of the Seurat to add UMAP and find clusters
    doublet_temp <- RunUMAP(doublet_temp, dims = 1:min_pc2)
    doublet_temp <- FindNeighbors(doublet_temp, dims = 1:min_pc2)
    doublet_temp <- FindClusters(doublet_temp, resolution = resolution)
    # pK identification (no ground truth)
    sweep_res <- paramSweep(doublet_temp, PCs = 1:min_pc2, sct = TRUE)
    sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
    bcmvn <- find.pK(sweep_stats)
    # The optimal pK is the maximum of the bimodality coefficient (BCmvn) distribution
    bcmvn_max <- bcmvn[which.max(bcmvn$BCmetric), ]
    optimal_pK <- as.numeric(levels(bcmvn_max$pK))[bcmvn_max$pK]
    # Homotypic doublet proportion estimate
    annotations <- doublet_temp@meta.data$seurat_clusters
    homotypic_prop <- modelHomotypic(annotations)
    nExp <- round(0.075 * nrow(doublet_temp@meta.data)) # Assuming 7.5% doublet formation rate (should be an option above)
    nExp_adj <- round(nExp * (1 - homotypic_prop))
    # Run DoubletFinder with adjusted classification stringency
    doublet_temp <- doubletFinder(doublet_temp, PCs = 1:min_pc2, pK = optimal_pK, nExp = nExp_adj, reuse.pANN = FALSE, sct = TRUE)
    # Create the appropriate metadata within the Seurat object
    index <- length(colnames(doublet_temp@meta.data))
    srat[['Doublets_optimalpK']] <- optimal_pK
    srat[['Doublets_MeanBC']] <- bcmvn_max$MeanBC
    srat[['Doublets_VarBC']] <- bcmvn_max$VarBC
    srat[['Doublets_BCmetric']] <- bcmvn_max$BCmetric
    srat[['Doublets_co1']] <- co1
    srat[['Doublets_co2']] <- co2
    srat[['Doublets_nExp']] <- nExp
    srat[['Doublets_nExp_adj']] <- nExp_adj
    srat[['Homotypic_prop']] <- homotypic_prop
    srat[['Doublets']] <- doublet_temp@meta.data[, index]
    srat[['Doublet_pANN']] <- doublet_temp@meta.data[, index - 1]
    # Return the data
    return(list(seq_id = srat, seq_id = bcmvn))
  }
  # Start parallel backend if requested
  if(cores > 1) {cl <- makeCluster(cores, outfile = 'log_DoubletFinder.txt'); registerDoParallel(cl)}
  # Create list of packages for parallel processing
  my_pkgs <- c('Seurat', 'DoubletFinder', 'doParallel', 'dplyr', 'data.table', 'readr',
               'here', 'Matrix', 'scuttle', 'SingleCellExperiment', 'scCustomize')
  # Loop through the different sequencing runs
  if(cores > 1) {
    srat_list <- foreach(seq_id = library_ids, .combine = 'comb', .packages = my_pkgs, .export = c('resolution'),
                         .multicombine = TRUE, .init = list(Seurat = list(), bcmvn_df = list()), .verbose = TRUE) %dopar% {
                           DoubletFinder_single_library(srat_file_path = srat_file_path, seq_id = seq_id, 
                                                        library_subset_var = library_subset_var,
                                                        resolution = resolution, min_pc2 = min_pc2)
                         }
  } else {
    srat_list <- foreach(seq_id = library_ids, .combine = 'comb', .packages = my_pkgs, .export = c('resolution'),
                         .multicombine = TRUE, .init = list(Seurat = list(), bcmvn_df = list()), .verbose = TRUE) %do% {
                           DoubletFinder_single_library(srat_file_path = srat_file_path, seq_id = seq_id,
                                                        library_subset_var = library_subset_var,
                                                        resolution = resolution, min_pc2 = min_pc2)
                         }
  }
  # Close parallel backend if it was used
  if(cores > 1) {stopCluster(cl)}
  names(srat_list[[1]]) <- library_ids
  names(srat_list[[2]]) <- library_ids
  # Remove the cell-specific ID prefixes (to prevent duplicated sample prefixes)
  foreach (i = library_ids) %do% {
    srat_list[[1]][[i]] <- RenameCells(srat_list[[1]][[i]], new.names = str_remove(colnames(srat_list[[1]][[i]]), paste0(i, '_')))
  }
  # Merge Seurat object
  Seurat <- Merge_Seurat_List(list_seurat = srat_list[[1]], project = project_name, add.cell.ids = library_ids)
  
  # Save outputs
  if (!dir.exists(dirname(output_file))) {
    dir.create(dirname(output_file))
  }
  saveRDS(Seurat, output_file)
  # Save the BCmvn data to file also
  saveRDS(srat_list[[2]], gsub('.rds', '_bcmvn.rds', output_file))
  # Return the data
  return(Seurat)
}