# Title  : scData_integration.R
# Role   : associated code sourced by the analysis scripts
# Purpose: Single-cell data integration helper functions.
# Author : Zhongyi Wang <zhongyi.wang@novartis.com>
# Date   : 2026-07-28
# Note   : Internal filesystem paths were replaced with placeholders
#          (<PROJECT_DIR>, <RAW_DATA_DIR>, <ANALYSIS_UTILS>, <PIPELINE_DIR>,
#          <SEQ_RUN>, <USER_DIR>, <HOME>) for public release.
######## filter_cells
filter_cells <- function(scData, min.cells = 20, min.features = 200, min.Mito = 10){
  # calculate the quantile range
  count.feature.ls <- scData@meta.data[, c("nCount_RNA", "nFeature_RNA")]
  count.feature.ls %<>% purrr::map(log10) %>% purrr::map(~c(10^(mean(.x) + 3*sd(.x)), 10^(mean(.x) - 3*sd(.x))))
  
  selected_c <- WhichCells(scData, expression = nFeature_RNA > min.features & 
                             nFeature_RNA < count.feature.ls[[2]][1] & 
                             nCount_RNA < count.feature.ls[[1]][1] &
                             percentMito < min.Mito)
  selected_f <- rownames(scData)[Matrix::rowSums(scData) > min.cells]
  
  scData <- subset(scData, features = selected_f, cells = selected_c)
  
  return(scData)
}

######## normalize_cells
normalize_cells <- function(scData) {
  scData[["percent.mt"]] <- PercentageFeatureSet(scData, pattern = "^MT-")
  scData <- subset(scData, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 30)
  print("SCTransform")
  scData <- suppressWarnings(SCTransform(scData, vars.to.regress = "percent.mt", verbose = TRUE, variable.features.n=3000))
  return(scData)
}

######## annotate_cells
annotate_cells <- function(scData,
                           reference_file="<USER_DIR>/projects/Rancho_dataintegration/single_cell_references/Nebion_SC/IO_HS_reference/reference_immunooncology_HS_2021_01_29.rds",
                           uwot_io_file = '<USER_DIR>/projects/Rancho_dataintegration/single_cell_references/Nebion_SC/IO_HS_reference/uwot_IO.tar') {
  query_exp <- GetAssayData(object = scData, slot = "counts", assay = "RNA")
  query_metadata <- scData@meta.data
  reference.io <- readRDS(reference_file)
  reference.io$save_uwot_path <- uwot_io_file
  query <- mapQuery(query_exp, query_metadata, reference.io, do_normalize = TRUE, do_umap = TRUE)
  query = knnPredict(query, reference.io, reference.io$meta_data$cell_type, k = 5)
  scData$automatic_cell_annotation <- query$meta_data$cell_type_pred_knn
  scData$cell_type_pred_knn_prob <- query$meta_data$cell_type_pred_knn_prob
  return(scData)
}

######## consolidate_annotation
consolidate_annotation <- function(scData) {
  cell_ann <- as.character(scData$automatic_cell_annotation)
  
  CD4_T_cells = c('CD4 naive T-cell', 'CD4 follicular helper T-cell', 'CD4 helper T-cell', 
                  'CD4 memory T-cell','CD4 Th17 T-cell', 'proliferating CD4 T-cell')
  
  CD8_T_cells = c('CD8 effector memory T-cell', 'CD8 exhausted resident memory T-cell', 'CD8 stem cell memory T-cell',
                  'CD8 activated cytotoxic T-cell', 'CD8 resident memory T-cell', 'proliferating CD8 T-cell',
                  'CD8 exhausted cytotoxic T-cell')
  
  Prolif_T_cells = c('proliferating T-cell')
  
  Tregs = c('CD4 regulatory T-cell', 'CD8 regulatory T-cell', 'proliferating regulatory T cell')
  
  Gamma_delta_T_cells = c('gamma delta T-cell')
  
  NK_T_cells = c('NK T-cell', 'activated NK T-cell')
  
  NK_cells = c('natural killer cell', 'proliferating natural killer cell')
  
  B_cells = c('GC-dependent memory B-cell', 'naive B-cell', 'GC-independent memory B-cell')
  
  Prolif_B_cells = c('proliferating B-cell')
  
  Plasma_cells = c('plasma cell')
  
  Prolif_plasma_cells = c('proliferating plasma cell')
  
  Macrophages = c('M1 macrophage', 'macrophage', 'M2 macrophage', 'proliferating macrophage', 'monocyte derived macrophage')
  
  Monocytes = c('classical monocyte', 'non-classical monocyte')
  
  # Monocyte_derived_macrophage = c('monocyte derived macrophage')
  
  DCs = c('conventional dendritic cell 1', 'conventional dendritic cell 2', 'activated conventional dendritic cell',
          'proliferating conventional dendritic cell 2', 'proliferating conventional dendritic cell 1')
  
  pDCs = c('plasmacytoid dendritic cell')
  
  Mast_cells = c("mast cell")
  
  Endothelial_cells = c('vein endothelium cell', 'tip endothelium cell', 'artery endothelium cell',
                        'lymphatic vessel endothelium cel', 'unspecified endothelium cell', 'capillary endothelium cell',
                        'stalk endothelium cell', 'proliferating endothelium cell')
  
  Epithelial_cells = c('epithelial cell', 'proliferating epithelial cell')
  
  Fibroblasts = c('myofibroblast', 'fibroblast', 'adipogenic fibroblast',
                  'proliferating fibroblast', 'blood vessel vascular smooth muscle cell',
                  'pericyte', 'proliferating pericyte')
  
  Mesothelial_cells = c("mesothelial cell")
  
  Other_pancreatic_cells =c("acinar cell", "exocrine cell", "secretory cell")
  
  Other_lung_cells = c( 'squamous alveolar type 1 cell', 'cuboidal alveolar type 2 cell', 'ciliated cell', 'goblet cell')
  
  Cancer_cells = c('cancer cell', 'proliferating cancer cell')
  
  Other_cells = c(Other_pancreatic_cells, Other_lung_cells, Cancer_cells)
  
  
  cell_ann[cell_ann %in% CD4_T_cells]                 <- 'CD4+ T cells'
  cell_ann[cell_ann %in% CD8_T_cells]                 <- 'CD8+ T cells'
  cell_ann[cell_ann %in% Prolif_T_cells]              <- 'Prolif. T cells'
  cell_ann[cell_ann %in% Tregs]                       <- 'Tregs'
  cell_ann[cell_ann %in% Gamma_delta_T_cells]         <- 'Gamma-delta T cells'
  cell_ann[cell_ann %in% NK_T_cells]                  <- 'NKT cells'
  cell_ann[cell_ann %in% NK_cells]                    <- 'NK cells'
  cell_ann[cell_ann %in% B_cells]                     <- 'B cells'
  cell_ann[cell_ann %in% Prolif_B_cells]              <- 'Prolif. B cells'
  cell_ann[cell_ann %in% Plasma_cells]                <- 'Plasma cells'
  cell_ann[cell_ann %in% Prolif_plasma_cells]         <- 'Prolif. plasma cells'
  cell_ann[cell_ann %in% Macrophages]                 <- 'Macrophages'
  cell_ann[cell_ann %in% Monocytes]                   <- 'Monocytes'
  #cell_ann[cell_ann %in% Monocyte_derived_macrophage] <- 'Monocyte-derived macrophages'
  cell_ann[cell_ann %in% DCs]                         <- 'DCs'
  cell_ann[cell_ann %in% pDCs]                        <- 'pDCs'
  cell_ann[cell_ann %in% Endothelial_cells]           <- 'Endothelial cells'
  cell_ann[cell_ann %in% Mast_cells]                  <- 'Mast cells'
  cell_ann[cell_ann %in% Epithelial_cells]            <- 'Epithelial cells'
  cell_ann[cell_ann %in% Fibroblasts]                 <- 'Fibroblasts'
  cell_ann[cell_ann %in% Mesothelial_cells]           <- 'Mesothelial cells'
  #cell_ann[cell_ann %in% Other_pancreatic_cells]      <- 'Other pancreatic cells'
  #cell_ann[cell_ann %in% Other_lung_cells]            <- 'Other lung cells'
  #cell_ann[cell_ann %in% Cancer_cells]                <- 'Cancer cells'
  cell_ann[cell_ann %in% Other_cells]                  <- 'Other cells'
  
  scData$cell_annotation_curated <- cell_ann
  
  return(scData)
}

######## cluster_cells
cluster_cells <- function(scData) {
  scData <- RunPCA(scData)
  # 2. Determine percent of variation associated with each PC. 
  #    Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
  #    Last point where change of % of variation is more than 0.1%. 
  pct <- scData@reductions$pca@stdev / sum(scData@reductions$pca@stdev) * 100
  cum <- cumsum(pct)
  numPC <- sort(which((pct[1:length(pct)-1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
  
  # 3. Clustering and UMAP
  scData <- FindNeighbors(scData, dims = 1:numPC)
  scData <- FindClusters(scData, resolution = 0.8, dims = 1:numPC)
  scData <- RunUMAP(scData, dims = 1:numPC)
  return(scData)
}

######## subsample_cells
subsample_cells <- function(scData, n.subsample=10000, n.seed = 42){
  set.seed(n.seed)
  s.index <- sample(1:nrow(scData@meta.data), n.subsample, replace = FALSE)
  scData <- scData[,s.index]
  s.meta.data <- scData@meta.data[s.index,]
  scData@meta.data <- s.meta.data
  return(scData)
}