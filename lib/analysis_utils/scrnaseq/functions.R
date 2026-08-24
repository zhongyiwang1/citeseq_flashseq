# Title  : functions.R
# Role   : associated code sourced by the analysis scripts
# Purpose: Single-cell analysis utility functions.
# Author : Zhongyi Wang <zhongyi.wang@novartis.com>
# Date   : 2026-07-28
# Note   : Internal filesystem paths were replaced with placeholders
#          (<PROJECT_DIR>, <RAW_DATA_DIR>, <ANALYSIS_UTILS>, <PIPELINE_DIR>,
#          <SEQ_RUN>, <USER_DIR>, <HOME>) for public release.
#' @name MinMaxScaler
#' @title Scale expression or specificity data
MinMaxScaler <- function(x, na.rm = TRUE) {
  # cap values to 99.9th percentile value for potential outliers
  quantile <- quantile(x, probs = 0.999, na.rm = TRUE)
  x[x > quantile] <- quantile
  # apply min-max scaling
  return((x - min(x)) /(max(x) - min(x)))
}


#' @name calcTau
#' @title Calculate Tau index per tissue or cell type
#' @description
#' This function first places all normalized expression values into decile/percentile bins.
#' For each gene, it then uses the bin profile (row of bin values) to calculate
#' a single tau value between 0 (non-specific) and 1 (absolutely specific).
#' Finally, for each gene it uses the tau value and normalized expression values
#' to identify a tau expression fraction between 0 (non-specific) and 1
#' (absolutely specific) which indicates the specificity of a single gene for
#' a single tissue or cell type.
#' @param  expr_data data frame of normalized expression values
#' @param prob_method method for probabilities, "decile" or "percentile"
#' @return
#' Returns a data frame of tau expression fractions indicating the specificity
#' of a gene for a tissue between 0 (not specific) and 1 (absolutely specific)
#' @examples
#' head(qnExp)
#' tauExp <- calcTau(qnExp)
#' head(tauExp)
calcTau <- function(expr_data, prob_method = "decile"){
  if (prob_method == "decile") {
    prob_values <- seq(0.1, 0.9, 0.1)
  } else if (prob_method == "percentile") {
    prob_values <- seq(0.01, 0.99, 0.01)
  }
  gene_ids <- row.names(expr_data)
  bin <- sapply(expr_data, function(x){
    y <- x[x != 0]
    decile.limits <- stats::quantile(y, probs = prob_values)
    x[x == 0] <- NA
    x <- lapply(x, function(x){1 + sum(x > decile.limits)})
    x[is.na(x)] <- 0
    return(as.numeric(x))
  })
  bin <- as.data.frame(bin)
  row.names(bin) <- gene_ids
  tau <- (rowSums(1-(bin/(do.call(pmax, bin)))))/(length(bin)-1)
  tau <- data.frame(tau = tau)
  z <- merge(tau, expr_data, by = "row.names", all = TRUE)
  z$Row.names <- as.character(z$Row.names)
  row.names(z) <- z$Row.names
  z <- z[,c(2:ncol(z))]
  z <- round(z[,1]*(z[,-1]/do.call(pmax, z[,-1])),digits=3)
  z <- merge(round(tau, digits = 3), z, by = "row.names", all = TRUE)
  z$Row.names <- as.character(z$Row.names)
  row.names(z) <- z$Row.names
  z <- z[,c(2:ncol(z))]
  return(z)
}


#' Calculate percent of expressing cells from scCustomize
#'
#' Calculates the percent of cells that express a given set of features by various grouping factors
#'
#' @param seurat_object Seurat object name.
#' @param features Feature(s) to plot.
#' @param threshold Expression threshold to use for calculation of percent expressing (default is 0).
#' @param group_by Factor to group the cells by.
#' @param split_by Factor to split the groups by.
#' @param entire_object logical (default = FALSE).  Whether to calculate percent of expressing cells
#' across the entire object as opposed to by cluster or by `group_by` variable.
#' @param assay Assay to pull feature data from.  Default is active assay.
#' @param slot Slot to pull feature data for.  Default is "data".
#'
#' @return A data.frame
#'
#' @references Part of code is modified from Seurat package as used by \code{\link[Seurat]{DotPlot}}
#' to generate values to use for plotting.  Source code can be found here:
#' \url{https://github.com/satijalab/seurat/blob/4e868fcde49dc0a3df47f94f5fb54a421bfdf7bc/R/visualization.R#L3391} (License: GPL-3).
#'
#' @import cli
#'
#' @export
#'
#' @concept stats
#'
#' @examples
#' \dontrun{
#' percent_stats <- Percent_Expressing(seurat_object = object, features = "Cx3cr1", threshold = 0)
#' }
#'

PercentExpressing <- function(
    seurat_object,
    features,
    threshold = 0,
    group_by = NULL,
    split_by = NULL,
    entire_object = FALSE,
    slot = "data",
    assay = NULL
) {
  # Check Seurat
  Is_Seurat(seurat_object = seurat_object)
  
  # set assay (if null set to active assay)
  assay <- assay %||% DefaultAssay(object = seurat_object)
  
  # Check features exist in object
  features_list <- Gene_Present(data = seurat_object, gene_list = features, print_msg = FALSE, case_check = TRUE, seurat_assay = assay)[[1]]
  
  # Check group_by is in object
  if (!is.null(x = group_by)) {
    possible_groups <- colnames(seurat_object@meta.data)
    if (!group_by %in% possible_groups) {
      cli_abort("Grouping variable {.val {group_by}} was not found in Seurat Object.")
    }
  }
  
  # Check split_by is in object
  if (!is.null(x = split_by)) {
    possible_groups <- colnames(seurat_object@meta.data)
    if (!split_by %in% possible_groups) {
      cli_abort("Splitting variable {.val {split_by}} was not found in Seurat Object.")
    }
  }
  
  # Pull Expression Info
  cells <- unlist(x = CellsByIdentities(object = seurat_object, idents = NULL))
  expression_info <- FetchData(object = seurat_object, vars = features_list, cells = cells, slot = slot)
  
  # Add grouping variable
  if (entire_object) {
    expression_info$id <- "All_Cells"
  } else {
    expression_info$id <- if (is.null(x = group_by)) {
      Idents(object = seurat_object)[cells, drop = TRUE]
    } else {
      seurat_object[[group_by, drop = TRUE]][cells, drop = TRUE]
    }
  }
  if (!is.factor(x = expression_info$id)) {
    expression_info$id <- factor(x = expression_info$id)
  }
  id.levels <- levels(x = expression_info$id)
  expression_info$id <- as.vector(x = expression_info$id)
  
  # Split data if split.by is true
  if (!is.null(x = split_by)) {
    splits <- seurat_object[[split_by, drop = TRUE]][cells, drop = TRUE]
    expression_info$id <- paste(expression_info$id, splits, sep = '_')
    unique.splits <- unique(x = splits)
    id.levels <- paste0(rep(x = id.levels, each = length(x = unique.splits)), "_", rep(x = unique(x = splits), times = length(x = id.levels)))
  }
  
  # Calculate percent expressing
  percent_expressing <- lapply(
    X = unique(x = expression_info$id),
    FUN = function(ident) {
      data.use <- expression_info[expression_info$id == ident, 1:(ncol(x = expression_info) - 1), drop = FALSE]
      pct.exp <- apply(X = data.use, MARGIN = 2, FUN = PercentAbove_Seurat, threshold = threshold)
      return(list(pct.exp = pct.exp))
    }
  )
  names(x = percent_expressing) <- unique(x = expression_info$id)
  
  # Convert & return data.frame
  row_dim_names <- features_list
  col_dim_names <- names(percent_expressing)
  mat_dims <- list(row_dim_names, col_dim_names)
  final_df <- data.frame(matrix(unlist(percent_expressing), nrow = length(features_list), byrow = FALSE, dimnames = mat_dims), stringsAsFactors = FALSE)
  return(final_df)
}


## Plot UMAP genes
my_palette <- c("lightgrey","blue")
#my_palette <- colorRampPalette(c("#bbeaf9", "#f01a29"), alpha=TRUE)(n=100)
umapGenesPlot <- function(metaTable = NULL, dataTable = NULL, geneUse = NULL, nCol = 2, 
                          colours = my_palette, orderedGeneNames = TRUE) {
  df <- data.frame(x = metaTable[,1], y = metaTable[,2], 
                   t(as.matrix(dataTable[which(rownames(dataTable) %in% geneUse),])))
  df <- reshape2::melt(df, id.vars = c('x','y')) # %>% dplyr::arrange(value)
  if(orderedGeneNames) { df$variable <- factor(df$variable, levels = geneUse) }
  p <- ggplot(df, aes(x = x, y = y, colour = value)) + 
    geom_point(size = 0.1, alpha = 0.7) + 
    scale_colour_gradientn(colours = colours) + 
    facet_wrap(~variable, ncol = nCol) + theme_classic() +
    labs(x = "UMAP_1", y = "UMAP_2", colour = "Expression") +
    theme(strip.background = element_blank(), strip.text.x = element_text(color="black", face="italic", size=8),
          axis.title.x=element_text(colour="black", size=10), axis.text.x=element_text(colour="black", size=8), 
          axis.title.y=element_text(colour="black", size=10), axis.text.y=element_text(colour="black", size=8),
          legend.title=element_text(colour="black", size=10), legend.text=element_text(colour="black", size=8))
  p
}

## Plot UMAP genes
umapGenesPerc <- function(metaTable = "", dataTable = "", geneUse = "") {
  p <- ggplot()+
    geom_point(aes(x=UMAP1, y=UMAP2, colour=logTable[geneUse,]), data=metaTable, size=2, shape=20) +
    scale_colour_gradient(low = "lightgray", high = "blue") +
    ggtitle(paste0(geneUse,": ",sum(logTable[geneUse,]>0)," cells (",round(sum(logTable[geneUse,]>0)/ncol(logTable)*100,2)," %)")) +
    theme_classic() + theme(plot.title = element_text(hjust = 0.5), legend.position = "none")
  print(p)
}


#' Normalize single cell data using any of the three methods (i.e., lognorm, sctransform, psiNorm)
#'
#' @param data count matrix
#' @param type type of normalization
#'
#' @return a normalized count matrix
#'
#' @concept normalization
#'
#' @examples
#'
suppressPackageStartupMessages({
  #library(Matrix)
  #library(argparse) # argument parsing
  #library(scLink) # for sclink_norm
  #library(sctransform) # for sctransform
  #library(PsiNorm) # for psiNorm
})

normData <- function(data, type){
  if (type == "lognorm"){
    norm_data <- sclink_norm(data, scale.factor = 1e4, gene.names = colnames(data)) # this is equivalent to lognorm essentially
    norm_data[which(is.na(norm_data))] <- 0.0
  } else if (type == "sctransform"){
    gene_by_cell <- t(data)
    cell_sparsity <- colSums(gene_by_cell)
    non_zero_idx <- which(cell_sparsity != 0)
    norm_mat <- matrix(0.0, dim(gene_by_cell)[1], dim(gene_by_cell)[2])
    row.names(norm_mat) <- row.names(gene_by_cell)
    colnames(norm_mat) <- colnames(gene_by_cell)
    tmp_data <- gene_by_cell[,non_zero_idx]
    res <- sctransform::vst(tmp_data)$y
    res_rows <- rownames(res)
    res_cols <- colnames(res)
    norm_mat[res_rows,res_cols] <- res
    norm_data <- t(norm_mat)
  } else if (type == "psiNorm"){
    res <- PsiNorm(t(data)) # requires gene x cell
    res[which(is.na(res))] <- 0.0
    norm_data <- t(res)
  } else {
    stop(sprintf("Unknown normalziation type: %s", type))
  }
  return (norm_data)
}


#' Calculate correlation coefficient between genes using any of the eight methods (i.e., pearson, spearman, covariance, scDesign2, GENIE3, PIDC, minet, ZILGM)
#'
#' @param data count matrix
#' @param type method for calculating correlation
#'
#' @return a correlation matrix
#'
#' @concept correlation
#'
#' @examples
#'
#'
suppressPackageStartupMessages({
  #library(Matrix)
  #library(argparse) # argument parsing
  #library(scone) # for different normalization schemes for single-cell RNA-seq
  #library(scLink) # for sclink_cor
  #library(scDesign2) # for fit_Gaussian_copula
  #library(GENIE3) # for GENIE3
  #library(PIDC) # for PIDC
  #library(minet) # for minet
})

computeCov <- function(data, type) {
  if (type == "pearson") {
    cov_mat <- cor(data, method = "pearson")
  } else if (type == "spearman") {
    cov_mat <- cor(data, method = "spearman")
  } else if (type == "covariance") {
    data <- apply(data, MARGIN = 2, FUN = function(x) { return(x - mean(x)) })
    cov_mat <- cov(data)
  } else if (type == "scLink") {
    cov_mat <- sclink_cor(data, ncores = 1, nthre = 10, dthre = 0.9)
  } else if (type == "scDesign2") {
    cov_mat <- fit_Gaussian_copula(t(data), jitter = FALSE, zp_cutoff = 1.1)$cov_mat # requires gene x cell
  } else if (type == "GENIE3") {
    cov_mat <- GENIE3(t(data)) # requires gene x cell
  } else if (type == "PIDC") {
    gene_sparsity <- colSums(data)
    non_zero_idx <- which(gene_sparsity != 0)
    cov_mat <- matrix(0.0, dim(data)[2], dim(data)[2])
    row.names(cov_mat) <- colnames(cov_mat) <- colnames(data)
    diag(cov_mat) <- 1.0
    tmp_data <- data[, non_zero_idx]
    tmp_cov_mat <- PIDC(t(tmp_data), verbose = FALSE) # requires gene x cell
    cov_mat[non_zero_idx, non_zero_idx] <- tmp_cov_mat
  } else if (type == "minet") {
    cov_mat <- minet(data) # requires cell x gene; default parameters method="mrnet", estimator="spearman"
  } else {
    stop(sprintf("Unkown covariance type %s!", type))
  }
  cov_mat[which(is.na(cov_mat))] <- 0.0
  return(cov_mat)
}

matrix_to_expression_df<- function(x, obj){
  df<- x %>%
    as.matrix() %>% 
    as.data.frame() %>%
    tibble::rownames_to_column(var= "gene") %>%
    tidyr::pivot_longer(cols = -1, names_to = "cell", values_to = "expression") %>%
    tidyr::pivot_wider(names_from = "gene", values_from = expression) %>%
    left_join(obj@meta.data %>% 
                tibble::rownames_to_column(var = "cell"))
  return(df)
}


get_expression_data<- function(obj, assay = "RNA", slot = "data", 
                               genes = NULL, cells = NULL){
  if (is.null(genes) & !is.null(cells)){
    df<- GetAssayData(obj, assay = assay, slot = slot)[, cells, drop = FALSE] %>%
      matrix_to_expression_df(obj = obj)
  } else if (!is.null(genes) & is.null(cells)){
    df <- GetAssayData(obj, assay = assay, slot = slot)[genes, , drop = FALSE] %>%
      matrix_to_expression_df(obj = obj)
  } else if (is.null(genes & is.null(cells))){
    df <- GetAssayData(obj, assay = assay, slot = slot)[, , drop = FALSE] %>%
      matrix_to_expression_df(obj = obj)
  } else {
    df<- GetAssayData(obj, assay = assay, slot = slot)[genes, cells, drop = FALSE] %>%
      matrix_to_expression_df(obj = obj)
  }
  return(df)
}