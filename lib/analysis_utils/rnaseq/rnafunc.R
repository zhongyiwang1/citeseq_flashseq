# Title  : rnafunc.R
# Role   : associated code sourced by the analysis scripts
# Purpose: Bulk RNA-seq / DESeq2 utility functions.
# Author : Zhongyi Wang <zhongyi.wang@novartis.com>
# Date   : 2026-07-28
# Note   : Internal filesystem paths were replaced with placeholders
#          (<PROJECT_DIR>, <RAW_DATA_DIR>, <ANALYSIS_UTILS>, <PIPELINE_DIR>,
#          <SEQ_RUN>, <USER_DIR>, <HOME>) for public release.
library(reshape2)

#### Median Scaling Normalization #### 
normalize_HK <- function (expdata) {
  names(expdata)
  #expdata <- log2(expdata) # optional, log2 transformed
  ### get genes that are expressed in all samples
  expdata.nonzero <- expdata[which(apply(expdata, 1, min) > 0), ]
  ## transform the expression levels into ranks
  expdata.ranks <- apply(expdata.nonzero, 2, rank)
  ## compute the variance of the ranks for each gene
  expdata.ranks.var <- apply(expdata.ranks, 1, var, na.rm = TRUE)
  ## rank the genes according to their variance
  expdata.nonzero.consrank <- rank(expdata.ranks.var)
  ## compute the median rank over all samples, for each gene
  median.rank <- apply(expdata.ranks, 1, median, na.rm = TRUE)
  ## get the genes which have a median rank in the 25%-75% range
  interquartile <- median.rank > (0.25 * length(median.rank)) & median.rank < (0.75 * length(median.rank))
  ## get the house-keeping genes: the 1000 genes with the most conserved ranks, among those that fall in the interquartile range
  hkgenes <- names(sort(expdata.nonzero.consrank[interquartile])[1:1000])
  ## compute the normalization coefficient for each sample =  the median of the RPKM of the hkgenes in that sample
  normcoeff <- apply(expdata.nonzero[hkgenes, ], 2, median, na.rm = TRUE)
  ## we want to bring all of the medians at the average of the medians (computed on all expressed genes)
  normcoeff <- normcoeff / mean(normcoeff)
  print(normcoeff)
  ## finally, normalize the data
  expdata.norm <- t(t(expdata) / normcoeff)
}

####
#' Screeplot for Principal Components
#'
#' @param pcobj an object returned by prcomp() or princomp()
#' @param type the type of scree plot.  'pev' corresponds proportion of explained variance, 
#' i.e. the eigenvalues divided by the trace. 'cev' corresponds to the cumulative proportion of explained variance, 
#' i.e. the partial sum of the first k eigenvalues divided by the trace.
#' @param PCs the number of PCs to plot
#' @export
#' @examples
#'   data(wine)
#'   wine.pca <- prcomp(wine, scale. = TRUE)
#'   print(ggscreeplot(wine.pca))
#'
ggscreeplot <- function(pcobj, type = c('pev', 'cev'), PCs = 10) {
  type <- match.arg(type)
  d <- pcobj$sdev^2
  yvar <- switch(type, 
                 pev = d / sum(d), 
                 cev = cumsum(d) / sum(d))
  
  yvar.lab <- switch(type,
                     pev = 'Percentage of explained variance',
                     cev = 'Cumulative percentage of explained variance')
  
  df <- data.frame(PC = 1:length(d), yvar = yvar)
  
  ggplot(data = df[1:as.integer(PCs),], aes(x = as.factor(PC), y = yvar * 100)) + 
    xlab('Principal component') + ylab(yvar.lab) +
    geom_bar(stat='identity') + theme_cowplot()
}

#### 
rule <- function(..., pad = "-") {
  title <- paste0(...)
  width <- getOption("width") - nchar(title) - 5
  cat(title, " ", stringr::str_dup(pad, width), "\n", sep = "")
}

#### spread data frame with multiple value columns
multi_spread <- function(df, key, value) {
  # quote key
  keyq <- rlang::enquo(key)
  # break value vector into quotes
  valueq <- rlang::enquo(value)
  s <- rlang::quos(!!valueq)
  df %>% gather(variable, value, !!!s) %>%
    unite(temp, !!keyq, variable) %>%
    spread(temp, value)
}

#### title
firstup <- function(x) {
  x <- tolower(x)
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  x
}

#### tpm
# https://www.biostars.org/p/335187/
tpm <- function(counts,len) {
  x <- counts/len
  return(t(t(x)*1e6/colSums(x)))
}

####
# http://www.sthda.com/english/wiki/ggplot2-violin-plot-quick-start-guide-r-software-and-data-visualization
# Function to produce summary statistics (mean and +/- sd)
data_summary <- function(x) {
  m <- mean(x)
  ymin <- m-sd(x)
  ymax <- m+sd(x)
  return(c(y=m,ymin=ymin,ymax=ymax))
}

####
check_and_reorder_metadata <- function(count.data, meta.data) {
  # check sample annotations for counts
  stopifnot(all(names(count.data) %in% row.names(meta.data)))
  
  # row order for meta.data must be column order for count.data
  idx <- match(names(count.data), row.names(meta.data))
  meta.data <- meta.data[idx, ]
  
  stopifnot(names(count.data) == row.names(meta.data))
  
  meta.data
}

####
latest_version <- function(stem, dir="cache") {
  f <- list.files(path=dir, pattern=sprintf("^%s", stem), full.names=T)
  n <- length(f)
  if (!n) {
    return(NULL)
  }
  
  f[n]
}

####
update_latest <- function(stem, dir="cache") {
  same <- sprintf("%s/%s.txt", dir, stem)
  blah <- file.remove(same)
  fn <- latest_version(stem, dir)
  blah <- file.link(fn, same)
}

####
#' renames a column on a data.frame
#'
#' @param df The date.frame
#' @param name The name of the column
#' @param replace_name The new name of the column
rename_col <- function(df, name, replace_name) {
  i <- which(names(df) == name)
  names(df)[i] <- replace_name
  df
}

####
# sanitized read function
read_table <- function(path, sep="\t", header=TRUE) {
  if (!file.exists(path)) {
    print(sprintf("File not found: %s", path))
    stopifnot(F)
    return(NULL)
  }
  r <- read.table(
    path,
    sep=sep, quote="", header=header,
    fill=FALSE,
    fileEncoding="utf-8",
    encoding="utf-8",
    stringsAsFactors=FALSE,
    comment.char=""
  )
  return(r)
}

####
write_table <- function(obj, path, digits=3) {
  if (digits > 0) {
    obj <- format(obj, digits=digits, trim=T, justify="none")
  } else {
    obj <- format(obj, trim=T, justify="none")
  }
  na2empty <- function(x) {
    idx <- x == "NA" | is.na(x)
    x[idx] <- ""
    return(x)
  }
  obj <- apply(obj, 2, na2empty)
  write.table(
    obj, file=path,
    sep="\t", row.names=FALSE, quote=FALSE,
    fileEncoding="utf-8", na="NA"
  )
}

####
output_filename <- function(stem, dir="cache") {
  if (!dir.exists(dir))
    dir.create(dir)
  filename <- sprintf("%s/%s-%s.txt", dir, stem, format(Sys.time(), "%Y%m%d%H%M"))
  filename
}

####
get_gene_info_biomart <- function(ids=NULL, mart_dataset="human", version=NULL, CACHE_ANNOT = "gene_annotation",
                                  geneIdType="ensembl_gene_id", removeMT=FALSE, removePseudogenes=FALSE, proteinCodingOnly=FALSE) {
  cached <- latest_version(CACHE_ANNOT)
  if (!is.null(cached) && Sys.getenv("REFRESH_ANNOT") == "") {
    cat("Using cached gene annotation.\n")
    annot <- read_table(cached)
    #row.names(annot) <- annot$ensembl_gene_id
    return(annot)
  }
  cat("Fetching gene annotation from BioMart.\n")
  dataset <- switch(
    mart_dataset,
    human="hsapiens_gene_ensembl",
    mouse="mmusculus_gene_ensembl",
    rat="rnorvegicus_gene_ensembl",
    ...=mart_dataset
  )
  
  if (is.null(version)) {
    ensembl <- biomaRt::useEnsembl(biomart='genes', dataset=dataset)
  } else {
    # listEnsemblArchives()
    ensembl <- biomaRt::useEnsembl(biomart='genes', dataset=dataset, version=as.integer(version))
  }
  
  # Print Ensembl version
  # print(biomaRt::listEnsembl(ensembl)[1,])
  
  # listAttributes(ensembl)
  # searchAttributes(mart = ensembl, pattern = "hgnc")
  # searchFilters(mart = ensembl, pattern = "ensembl.*id")
  attrs <- c(
    "ensembl_gene_id",
    #"ensembl_transcript_id",
    "chromosome_name",
    "entrezgene_id",
    #"hgnc_symbol",
    "external_gene_name",
    "gene_biotype",
    "description"
    )
  
  ids <- sort(unique(ids))
  gidx <- grepl("^ENS([A-Z]{3})?G", ids)
  tidx <- grepl("^ENS([A-Z]{3})?T", ids)
  queries <- list(
    ensembl_gene_id=ids[gidx],
    ensembl_transcript_id=ids[tidx],
    external_gene_name=ids
  )
  
  annot <- data.frame()
  annot <- biomaRt::getBM(
    attributes=attrs,
    filters=geneIdType,
    values=queries[[geneIdType]],
    mart=ensembl
  )
  
  annot$description <- gsub(" \\[.*\\]$", "", annot$description)
  annot <- rename_col(annot, "external_gene_name", "gene_symbol")
  
  # filter out genes
  if (removeMT) {
    idx <- annot$chromosome_name != "MT"
    annot <- annot[idx,]
  }
  if (removePseudogenes) {
    idx <- !grepl("pseudogene", annot$gene_biotype)
    annot <- annot[idx,]
  }
  if (proteinCodingOnly) {
    idx <- annot$gene_biotype %in% 
                               c("protein_coding", "IG_C_gene", "IG_D_gene", "IG_J_gene", 
                                 "IG_LV_gene", "IG_M_gene", "IG_V_gene", "IG_Z_gene", 
                                 "TR_C_gene", "TR_D_gene", "TR_gene", "TR_J_gene", "TR_V_gene")
    annot <- annot[idx,]
  }
  
  output <- output_filename(CACHE_ANNOT)
  write_table(annot, output)
  update_latest(CACHE_ANNOT)
  
  annot
}

####
get_transcript_info_biomart <- function(ids=NULL, mart_dataset="human", version=NULL, CACHE_ANNOT = "gene_annotation",
                                  geneIdType="ensembl_transcript_id", removeMT=FALSE, removePseudogenes=FALSE, proteinCodingOnly=FALSE) {
  cached <- latest_version(CACHE_ANNOT)
  if (!is.null(cached) && Sys.getenv("REFRESH_ANNOT") == "") {
    cat("Using cached gene annotation.\n")
    annot <- read_table(cached)
    #row.names(annot) <- annot$ensembl_gene_id
    return(annot)
  }
  cat("Fetching gene annotation from BioMart.\n")
  dataset <- switch(
    mart_dataset,
    human="hsapiens_gene_ensembl",
    mouse="mmusculus_gene_ensembl",
    rat="rnorvegicus_gene_ensembl",
    ...=mart_dataset
  )
  
  if (is.null(version)) {
    ensembl <- biomaRt::useEnsembl(biomart='genes', dataset=dataset)
  } else {
    ensembl <- biomaRt::useEnsembl(biomart='genes', dataset=dataset, version=as.integer(version))
  }
  
  attrs <- c(
    "ensembl_transcript_id",
    "ensembl_gene_id",
    "chromosome_name",
    "entrezgene_id",
    "external_gene_name",
    "gene_biotype",
    "description"
  )
  
  ids <- sort(unique(ids))
  gidx <- grepl("^ENS([A-Z]{3})?G", ids)
  tidx <- grepl("^ENS([A-Z]{3})?T", ids)
  queries <- list(
    ensembl_gene_id=ids[gidx],
    ensembl_transcript_id=ids[tidx],
    external_gene_name=ids
  )
  
  annot <- data.frame()
  annot <- biomaRt::getBM(
    attributes=attrs,
    filters=geneIdType,
    values=queries[[geneIdType]],
    mart=ensembl
  )
  
  annot$description <- gsub(" \\[.*\\]$", "", annot$description)
  annot <- rename_col(annot, "external_gene_name", "gene_symbol")
  
  # filter out genes
  if (removeMT) {
    idx <- annot$chromosome_name != "MT"
    annot <- annot[idx,]
  }
  if (removePseudogenes) {
    idx <- !grepl("pseudogene", annot$gene_biotype)
    annot <- annot[idx,]
  }
  if (proteinCodingOnly) {
    idx <- annot$gene_biotype %in% 
      c("protein_coding", "IG_C_gene", "IG_D_gene", "IG_J_gene", 
        "IG_LV_gene", "IG_M_gene", "IG_V_gene", "IG_Z_gene", 
        "TR_C_gene", "TR_D_gene", "TR_gene", "TR_J_gene", "TR_V_gene")
    annot <- annot[idx,]
  }
  
  output <- output_filename(CACHE_ANNOT)
  write_table(annot, output)
  update_latest(CACHE_ANNOT)
  
  annot
}


####
remove_unannotated_genes <- function(counts, annot) {
  ids_keep <- row.names(counts) %in% row.names(annot)
  counts <- counts[ids_keep, ]
  
  # bring rows in the same order in both dataframes
  idx <- match(row.names(counts), row.names(annot))
  annot <- annot[idx, ]
  
  list(
    counts=counts,
    gene_annot=annot
  )
}

####
#'\code{gmt_to_csv}
#'
#'This function is designed to convert a gmt file into a two column dataframe where first column correspond to omic features and second column correspond to associated terms.
#'
#'@param gmtfile a full path name of the gmt file to be converted
#'@param outfile an optional output file name. If none is provided, the function will simply return a dataframe.
#'If outfile is provided with a full length path name file, the dataframe will be written as a csv file to the path provided.
#'@return a two column dataframe where first column correspond to omic features and second column correspond to associated terms.
gmt_to_csv <- function(gmtfile, fast = T)
{
  if(fast)
  {
    genesets = GSEABase::getGmt(con = gmtfile)
    genesets = unlist(genesets)
    
    gene_to_term =plyr::ldply(genesets,function(geneset){
      temp <- geneIds(geneset)
      temp2 <- setName(geneset)
      temp3 <- as.data.frame(cbind(temp,rep(temp2,length(temp))))
      
    },.progress = plyr::progress_text())
    names(gene_to_term) <- c("gene","term")
    return(gene_to_term[complete.cases(gene_to_term),])
  }
  else
  {
    genesets = getGmt(con = gmtfile)
    genesets = unlist(genesets)
    
    gene_to_term <- data.frame(NA,NA)
    names(gene_to_term) <- c("gene","term")
    for (geneset in genesets)
    {
      temp <- geneIds(geneset)
      temp2 <- setName(geneset)
      temp3 <- as.data.frame(cbind(temp,rep(temp2,length(temp))))
      names(temp3) <- c("gene","term")
      gene_to_term <- rbind(gene_to_term,temp3)
    }
    
    return(gene_to_term[complete.cases(gene_to_term),])
  }
}

####
# Based on GO terms
#_____________________________
# go_id = a GO identifier, e.g. "GO:0007049"
# returns a list of ensembl gene identifiers annotated with this GO ID or one of its child terms
GO_to_gene = function(go_id, organism = "human"){
  if(organism == "human"){
    library(org.Hs.eg.db)
    gene_eg = get(go_id,org.Hs.egGO2ALLEGS) # retrieve all entrez gene identifiers mapping to go_id
    gene_ens = unlist(lapply(gene_eg, function(x) get(x,org.Hs.egENSEMBL))) #convert to ensembl
  } else if(organism == "mouse"){
    library(org.Mm.eg.db)
    gene_eg = get(go_id,org.Mm.egGO2ALLEGS) # retrieve all entrez gene identifiers mapping to go_id
    gene_ens = unlist(lapply(gene_eg, function(x) get(x,org.Mm.egENSEMBL))) #convert to ensembl
  } else {stop("Organism has to be human or mouse.")}
  return(gene_ens)
}

####
MultiGenesLinePlot <- function(tpmTable, cpmTable, dds, metaTable, intGenes, geneTable, 
                               nCol = 4, dataset="", padjXaxis=NA, orderedGeneNames = TRUE, tpmORcpm="tpm") {
  
  if (tpmORcpm == "tpm") { 
    expTable <- tpmTable; ylabel = "log(TPM+1)" 
  } else if (tpmORcpm == "cpm") { 
    expTable <- cpmTable; ylabel = "log(CPM+1)" 
  } 
  
  if(is.na(padjXaxis)) { print("Please define the X-axis of padj.") }
  df <- data.frame(count=numeric(), Timepoint=factor(), Treatment=factor(), 
                   Gene=factor(), exp=numeric(), padj=numeric(),
                   x=numeric(), y=numeric(), stringsAsFactors=FALSE) 
  ann_text <- data.frame(gene=character(), padj=character(), x=numeric(), y=numeric(), stringsAsFactors=FALSE) 
  i = 1; genes <- vector()
  
  for (gene in intGenes) {
    if (gene %in% rownames(dds) & gene %in% rownames(expTable)) { 
      p <- plotCounts(dds, gene = gene, intgroup = c("Timepoint","Treatment"), returnData = TRUE)
      p$Gene <- rep(gene, dim(p)[1])
      p$exp <- expTable[gene,]
      if (!is.na(results(dds)[gene,"padj"])) {
        p$padj[1] <- paste0("padj = ", formatC(results(dds)[gene,"padj"], format="e", digits=2)); p$padj[2:dim(p)[1]] <- NA
      } else { 
        p$padj[1] <- "padj = 1"; p$padj[2:dim(p)[1]] <- NA 
      }
      p$y[1] <- log(max(p$exp)+1); p$y[2:dim(p)[1]] <- NA
      p$x[1] <- padjXaxis; p$x[2:dim(p)[1]] <- NA
      df <- rbind(df, p)
      ann_text[i,"gene"] <- gene; ann_text[i,"padj"] <- results(dds)[gene,"padj"]
      ann_text[i,"x"] <- padjXaxis; ann_text[i,"y"] <- 4;
      i <- i + 1
      genes <- c(genes, gene)
      rm(p)
    }
  }
  
  # order genes by gene symbol
  if(orderedGeneNames) { 
    df$Gene <- factor(df$Gene, levels = genes) 
    ann_text$gene <- factor(ann_text$gene, levels = genes)
  }
  ### dataset options
  if (stringr::str_detect(dataset, "BDL")) {
    df$Treatment <- ifelse(df$Treatment == "Control", "Control", "BDL")
    df$Treatment <- factor(df$Treatment, levels = c("BDL","Control"))
    
    df$color <- "black"
    df$exp = df$exp + 1
    for (gene in intGenes) {
      if (gene %in% rownames(dds) & gene %in% rownames(expTable)) { 
        if (((median((df %>% dplyr::filter(Gene == gene & Treatment == "BDL" & Timepoint == 5))$exp) /
              median((df %>% dplyr::filter(Gene == gene & Treatment == "Control" & Timepoint == 5))$exp)) /
             (median((df %>% dplyr::filter(Gene == gene & Treatment == "BDL" & Timepoint == 1))$exp) /
              median((df %>% dplyr::filter(Gene == gene & Treatment == "Control" & Timepoint == 1))$exp))) > 1) {
          if (as.numeric(sub("padj = ", "", df[which(df$Gene == gene)[1],"padj"])) < 0.05) {df[which(df$Gene == gene)[1],"color"] = "green4"}
        } else if (((median((df %>% dplyr::filter(Gene == gene & Treatment == "BDL" & Timepoint == 5))$exp) /
                     median((df %>% dplyr::filter(Gene == gene & Treatment == "Control" & Timepoint == 5))$exp)) /
                    (median((df %>% dplyr::filter(Gene == gene & Treatment == "BDL" & Timepoint == 1))$exp) /
                     median((df %>% dplyr::filter(Gene == gene & Treatment == "Control" & Timepoint == 1))$exp))) < 1) {
          if (as.numeric(sub("padj = ", "", df[which(df$Gene == gene)[1],"padj"])) < 0.05) {df[which(df$Gene == gene)[1],"color"] = "red2"}
        }
      }
    }    
  } else { print("Please name the dataset.") }
  ###
  theme_set(theme_classic(base_size = 8))
  p <- ggplot(df, aes(x = as.integer(as.character(Timepoint)), y = log(exp), color = Treatment, group = Treatment)) + 
    geom_point(size = 0.5) + ggtitle("") + xlab("Week") + ylab(ylabel) +
    geom_smooth(se = FALSE, method = "loess", formula = y ~ x, size = 0.5) +
    facet_wrap(~Gene, ncol = nCol, scales = "free_y") + 
    scale_x_continuous(breaks=as.integer(as.character(Timepoint))) +
    theme(strip.text.x = element_text(color="black", face="bold.italic")) + 
    scale_colour_manual(values=c("dodgerblue3","grey50")) + 
    theme(axis.title.x=element_text(colour="black", size=8), axis.text.x=element_text(colour="black",  size=6), 
          axis.title.y=element_text(colour="black", size=8), axis.text.y=element_text(colour="black", size=6),
          legend.title=element_text(colour="black", size=8), legend.text=element_text(colour="black", size=6)) 
  
  p <- p + geom_text(aes(x=x, y=y, label=padj),color=df$color, size=2)
  
  print(p)
  print(ann_text)
} 

suppressPackageStartupMessages({
  library(AnnotationHub)
  library(AnnotationDbi)
  library(GenomicFeatures)
  ## Default to human but allow override via org_pkg argument below.
  suppressWarnings(suppressMessages(library(org.Hs.eg.db)))
})

#' Auto-add gene lengths (basepairs), assuming rownames are Gene Symbols by default
#'
#' @param dds DESeqDataSet
#' @param species_query character vector passed to AnnotationHub::query for EnsDb/TxDb lookup
#' @param org_pkg character name of the organism package (default "org.Hs.eg.db")
#' @param default_id_type keytype for rownames(dds); default "SYMBOL"
#'                       (alternatives: "ENSEMBL", "ENTREZID")
#'
add_gene_lengths_auto <- function(
    dds,
    species_query   = c("Homo sapiens", "GRCh38"),
    org_pkg         = "org.Hs.eg.db",
    default_id_type = "SYMBOL"
) {
  stopifnot(inherits(dds, "DESeqDataSet"))
  
  # 1) If tximport already added avgTxLength, fpkm() will use it automatically
  if ("avgTxLength" %in% assayNames(dds)) {
    message("avgTxLength found; fpkm() will use it automatically. No basepairs needed.")
    return(dds)
  }
  
  # 2) If rowRanges are present and valid, compute union length per row
  rr <- tryCatch(rowRanges(dds), error = function(e) NULL)
  
  use_rr <- !is.null(rr) && length(rr) == nrow(dds) && (
    (is(rr, "GRanges")     && isTRUE(all(!is.na(seqnames(rr))))) ||
      (is(rr, "GRangesList") && isTRUE(all(!is.na(seqnames(unlist(rr))))))
  )
  
  if (use_rr) {
    message("Using existing rowRanges to compute union exon lengths.")
    if (is(rr, "GRangesList")) {
      gene_bp <- vapply(rr, function(gr) sum(width(reduce(gr))), numeric(1))
      mcols(dds)$basepairs <- as.numeric(gene_bp[ match(rownames(dds), names(gene_bp)) ])
    } else {
      mcols(dds)$basepairs <- as.numeric(width(reduce(rr)))
    }
    return(dds)
  }
  
  # 3) Fetch an EnsDb/TxDb via AnnotationHub
  message("Fetching an EnsDb/TxDb from AnnotationHub to compute gene lengths...")
  ah <- AnnotationHub::AnnotationHub()
  q  <- AnnotationHub::query(ah, c("EnsDb", species_query))
  if (length(q) == 0) q <- AnnotationHub::query(ah, c("TxDb", species_query))
  if (length(q) == 0) {
    stop("No EnsDb/TxDb found via AnnotationHub for query: ",
         paste(species_query, collapse = ", "))
  }
  
  # pick the most recent resource
  idx <- which.max(as.POSIXct(q$rdatadateadded))
  edb_or_txdb <- q[[idx]]
  
  # exonsBy(..., by="gene") works for TxDb and EnsDb objects
  ex_by_gene <- GenomicFeatures::exonsBy(edb_or_txdb, by = "gene")
  
  # Compute union exon length per gene (basepairs)
  gene_len_all <- vapply(ex_by_gene, function(gr) sum(width(reduce(gr))), numeric(1))
  # names(gene_len_all) are usually ENSEMBL gene IDs (Ensembl gene IDs without version)
  
  # Helper to map IDs using the specified organism package
  map_and_assign <- function(from_ids, from_keytype, to_column) {
    # Load org package dynamically if not loaded
    if (!requireNamespace(org_pkg, quietly = TRUE)) {
      stop("Organism package '", org_pkg, "' is not installed/available.")
    }
    AnnotationDbi::mapIds(get(org_pkg),
                          keys      = from_ids,
                          keytype   = from_keytype,
                          column    = to_column,
                          multiVals = "first")
  }
  
  ids <- rownames(dds)
  gene_len <- rep(NA_real_, length(ids))
  names(gene_len) <- ids
  
  # --- Mapping strategy (Symbol-first default) ---
  # 0) If user says rownames are already ENSEMBL, try direct match first
  if (toupper(default_id_type) == "ENSEMBL") {
    direct <- gene_len_all[ match(ids, names(gene_len_all)) ]
    if (!all(is.na(direct))) gene_len <- direct
  }
  
  # 1) Try SYMBOL -> ENSEMBL (default path)
  if (toupper(default_id_type) == "SYMBOL" || mean(is.na(gene_len)) > 0.3) {
    message("Mapping rownames as SYMBOL -> ENSEMBL (", org_pkg, ").")
    ens_by_symbol <- tryCatch(map_and_assign(ids, "SYMBOL", "ENSEMBL"), error = function(e) NULL)
    if (!is.null(ens_by_symbol)) {
      # If multiple Ensembl IDs per symbol, 'first' was used; user can refine if needed
      gene_len_sym <- gene_len_all[ ens_by_symbol ]
      gene_len[is.na(gene_len)] <- gene_len_sym[is.na(gene_len)]
    }
  }
  
  # 2) Try direct ENSEMBL (in case some rownames actually are Ensembl)
  if (mean(is.na(gene_len)) > 0.3) {
    message("Also attempting direct ENSEMBL ID match to lengths.")
    direct <- gene_len_all[ match(ids, names(gene_len_all)) ]
    fill <- is.na(gene_len) & !is.na(direct)
    gene_len[fill] <- direct[fill]
  }
  
  # 3) Try ENTREZID -> ENSEMBL as a last resort
  if (mean(is.na(gene_len)) > 0.3) {
    message("Trying ENTREZID -> ENSEMBL (", org_pkg, ").")
    ens_by_entrez <- tryCatch(map_and_assign(ids, "ENTREZID", "ENSEMBL"), error = function(e) NULL)
    if (!is.null(ens_by_entrez)) {
      gene_len_entrez <- gene_len_all[ ens_by_entrez ]
      fill <- is.na(gene_len) & !is.na(gene_len_entrez)
      gene_len[fill] <- gene_len_entrez[fill]
    }
  }
  
  # Sanity check
  if (sum(!is.na(gene_len)) < 0.5 * length(gene_len)) {
    stop("Could not assign lengths to at least 50% of genes. ",
         "Check that your gene IDs (rownames) are Symbols for this organism, or set default_id_type accordingly. ",
         "You can also pass org_pkg for non-human species (e.g., 'org.Mm.eg.db').")
  }
  
  mcols(dds)$basepairs <- as.numeric(gene_len)
  dds
}