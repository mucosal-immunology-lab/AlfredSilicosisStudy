# Define a function for low-pass filtering and Seurat object assembly
filter_and_assemble_Seurat <- function(export_directory, output_file, data_option = 'GeneFull_Ex50pAS', 
				       project_name  = 'Project', cores = 1, use_scuttle_thresholds = FALSE, min_RNA_count = 1000,  
				       min_RNA_features = 300, max_percent_Mito = 25, min_log10GenesPerUMI = 0.8) {
  # Create list of packages for parallel processing
  my_pkgs <- c('Seurat', 'doParallel', 'dplyr', 'data.table', 'here', 'Matrix', 'scuttle', 'SingleCellExperiment')
  # List all the samples in the export files folder
  samples <- list.dirs(export_directory, full.names = FALSE, recursive = FALSE)
  # Set up parallel processing if multiple cores provided
  if (cores > 1) { cl <- makeCluster(cores); registerDoParallel(cl) }
  # Loop through the different samples, add metadata
  srat_list <- foreach(seq_id = samples, .packages = my_pkgs, .export = c('export_directory'), .verbose = TRUE) %dopar% {
    # Set initial options
    set.seed(2024)
    options(Seurat.object.assay.version = "v3")
    # Read in soupX corrected values
    matrix <- Read10X(here(export_directory, seq_id, data_option, 'soupX_corrected'))
    srat <- CreateSeuratObject(counts = matrix, project = gsub('\\.Solo\\.out', '', seq_id))
    # Get spliced and unspliced counts per cell and % (low % intronic = apoptotic cell)
    # First need to separate the Velocyto data into its respective spliced and unspliced folders for Read10X function
    if(!dir.exists(here(export_directory, seq_id, 'Velocyto', 'filtered', 'spliced'))) {
      dir.create(here(export_directory, seq_id, 'Velocyto', 'filtered', 'spliced'))
      file.copy(from = here(export_directory, seq_id, 'Velocyto', 'filtered', 'spliced.mtx.gz'),
                to = here(export_directory, seq_id, 'Velocyto', 'filtered', 'spliced', 'matrix.mtx.gz'))
      file.copy(from = here(export_directory, seq_id, 'Velocyto', 'filtered', 'features.tsv.gz'),
                to = here(export_directory, seq_id, 'Velocyto', 'filtered', 'spliced', 'features.tsv.gz'))
      file.copy(from = here(export_directory, seq_id, 'Velocyto', 'filtered', 'barcodes.tsv.gz'),
                to = here(export_directory, seq_id, 'Velocyto', 'filtered', 'spliced', 'barcodes.tsv.gz'))
    }
    if(!dir.exists(here(export_directory, seq_id, 'Velocyto', 'filtered', 'unspliced'))) {
      dir.create(here(export_directory, seq_id, 'Velocyto', 'filtered', 'unspliced'))
      file.copy(from = here(export_directory, seq_id, 'Velocyto', 'filtered', 'unspliced.mtx.gz'),
                to = here(export_directory, seq_id, 'Velocyto', 'filtered', 'unspliced', 'matrix.mtx.gz'))
      file.copy(from = here(export_directory, seq_id, 'Velocyto', 'filtered', 'features.tsv.gz'),
                to = here(export_directory, seq_id, 'Velocyto', 'filtered', 'unspliced', 'features.tsv.gz'))
      file.copy(from = here(export_directory, seq_id, 'Velocyto', 'filtered', 'barcodes.tsv.gz'),
                to = here(export_directory, seq_id, 'Velocyto', 'filtered', 'unspliced', 'barcodes.tsv.gz'))
    }
    
    # Read in the splice data and create summary variables
    spliced <- Read10X(here(export_directory, seq_id, 'Velocyto', 'filtered', 'spliced'))
    spliced_counts <- colSums(spliced) %>% as.numeric()
    unspliced <- Read10X(here(export_directory, seq_id, 'Velocyto', 'filtered', 'unspliced'))
    unspliced_counts <- colSums(unspliced) %>% as.numeric()
    percent_unspliced <- (unspliced_counts / (spliced_counts + unspliced_counts)) * 100
    
    # Get the names of the splice data
    splice_samples <- intersect(colnames(spliced), colnames(unspliced))
    
    # Filter out barcodes for which splice data doesn't exist
    srat[['barcode']] <- as.character(colnames(srat@assays$RNA))
    srat <- subset(srat, subset = barcode %in% splice_samples)
    
    rm(spliced, unspliced, matrix)
    gc()
    
    # Append QC metrics to use
    srat[['total_unspliced']] <- unspliced_counts
    srat[['total_spliced']] <- spliced_counts
    srat[['percent_unspliced']] <- percent_unspliced
    srat[['percent_mt']] <- PercentageFeatureSet(object = srat, pattern = '^MT-|^mt-')
    srat[['percent_rb']] <- PercentageFeatureSet(object = srat, pattern = '^RPS|^RPL|^Rps|^Rpl')
    srat[['percent_hb']] <- PercentageFeatureSet(object = srat, pattern = '^HB[^(P)]|^Hb[^(P)]')
    srat[['logit_rb']] <- qlogis(((srat$nCount_RNA * srat$percent_rb / 100) + 1) / (srat$nCount_RNA + 2))
    srat[['logit_hb']] <- qlogis(((srat$nCount_RNA * srat$percent_hb / 100) + 1) / (srat$nCount_RNA + 2))
    srat[['log10GenesPerUMI']] <- log10(srat$nFeature_RNA) / log10(srat$nCount_RNA) # Complexity
    
    # Do basic filtering prior to doublet correction
    sc_srat <- as.SingleCellExperiment(srat)
    is_mito <- grep('MT-|mt-', rownames(sc_srat))
    per_cell <- perCellQCMetrics(sc_srat, subsets = list(Mito = is_mito))
    per_cell$unspliced_percent <- srat$percent_unspliced
    per_cell$complexity <- srat$log10GenesPerUMI
    
    low_total <- isOutlier(per_cell$sum, type = 'lower', log = TRUE)
    threshold <- attr(low_total, 'threshold')[1]
    qc_lib <- srat@meta.data$nCount_RNA > threshold
    srat[['scuttle_nCount_RNA']] <- as.numeric(threshold)
    
    low_total <- isOutlier(per_cell$detected, type = 'lower', log = TRUE)
    threshold <- attr(low_total, 'threshold')[1]
    qc_nexprs <- srat@meta.data$nFeature_RNA > threshold
    srat[['scuttle_nFeatureRNA']] <- as.numeric(threshold)
    
    low_total <- isOutlier(per_cell$complexity, type = 'lower', log = TRUE)
    threshold <- attr(low_total, 'threshold')[1]
    qc_complex <- srat@meta.data$log10GenesPerUMI > threshold
    srat[['scuttle_complexity']] <- as.numeric(threshold)
    
    low_total <- isOutlier(per_cell$subsets_Mito_percent, type = 'higher', log = FALSE)
    threshold <- attr(low_total, 'threshold')[2]
    qc_mito <- srat@meta.data$percent_mt < threshold
    srat[['scuttle_percent_mito']] <- as.numeric(threshold)
    
    low_total <- isOutlier(per_cell$unspliced_percent, type = 'lower', log = FALSE)
    threshold <- attr(low_total, 'threshold')[1]
    qc_unspliced_low <- srat@meta.data$percent_unspliced > threshold
    srat[['scuttle_unspliced_percent_low']] <- as.numeric(threshold)
    
    low_total <- isOutlier(per_cell$unspliced_percent, type = 'higher', log = FALSE)
    threshold <- attr(low_total, 'threshold')[2]
    qc_unspliced_high <- srat@meta.data$percent_unspliced < threshold
    srat[['scuttle_unspliced_percent_high']] <- as.numeric(threshold)
    
    # Alternative options for hard-coding cut-offs (double check, but can preferable to use these)
    if(!use_scuttle_thresholds) {
      qc_lib <- srat@meta.data$nCount_RNA > min_RNA_count
      qc_nexprs <- srat@meta.data$nFeature_RNA > min_RNA_features
      qc_mito <- srat@meta.data$percent_mt < max_percent_Mito
      qc_complex <- srat@meta.data$log10GenesPerUMI > min_log10GenesPerUMI
    }
    
    # For function, want to be able to refilter and resubset with higher thresholds
    
    discard_all <- qc_lib & qc_nexprs & qc_mito & qc_complex
    srat$discard_all <- discard_all
    srat <- subset(x = srat, subset = discard_all == 'TRUE')
    rm(sc_srat)
    gc()
    
    srat[['sample']] <- seq_id
    
    # Return Seurat
    return(srat)
  }; names(srat_list) <- gsub('\\.Solo\\.out', '', samples)
  stopCluster(cl)
  
  # Merge Seurat list and save to disk
  sample_ids <- gsub('\\.Solo\\.out', '', samples)
  srat <- Merge_Seurat_List(list_seurat = srat_list,
                            add.cell.ids = sample_ids,
                            project = project_name)
  # Save output
  if (!dir.exists(dirname(output_file))) {
    dir.create(dirname(output_file), recursive = TRUE)
  }
  saveRDS(srat, output_file)
}