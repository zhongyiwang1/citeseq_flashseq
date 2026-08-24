# Title  : gopathway.R
# Role   : associated code sourced by the analysis scripts
# Purpose: GO / pathway enrichment helper functions.
# Author : Zhongyi Wang <zhongyi.wang@novartis.com>
# Date   : 2026-07-28
# Note   : Internal filesystem paths were replaced with placeholders
#          (<PROJECT_DIR>, <RAW_DATA_DIR>, <ANALYSIS_UTILS>, <PIPELINE_DIR>,
#          <SEQ_RUN>, <USER_DIR>, <HOME>) for public release.
GoPathwayAnalysis <- function(res = NULL, species = NULL, title = NULL, pCutoff = 0.05, LFCcutoff = 0, return_data = TRUE, 
                              working_directory = "", showCategoryNum = 20, GO = TRUE, KEGG = FALSE, Reactome = FALSE,
                              internal = FALSE, intGenes = NULL, sig.up_only = FALSE, sig.down_only = FALSE) {
  # https://yulab-smu.github.io/clusterProfiler-book/chapter12.html
  if(is.null(title)){title = "unnamed"}
  outputPath <- working_directory
  dir.create(outputPath, recursive = TRUE, showWarnings = FALSE)
  library(clusterProfiler)
  library(ReactomePA)
  library(DOSE)
  library(enrichplot)
  if (requireNamespace("GOstats", quietly = TRUE)) library(GOstats) # optional; not required by the analyses below
  library(ggplot2)
  #library(dplyr)
  library(AnnotationForge); available.dbschemas()
  set.seed(42)
  
  if (species == "human") {
    library(org.Hs.eg.db); db <- org.Hs.eg.db # keytypes(org.Hs.eg.db)
  } else if (species == "mouse") {
    library(org.Mm.eg.db); db <- org.Mm.eg.db # keytypes(org.Mm.eg.db)
  } else if (species == "rat") {
    library(org.Rn.eg.db); db <- org.Rn.eg.db # keytypes(org.Rn.eg.db)
  }
  
  resDE <- as.data.frame(res)
  sig.up <- resDE[which(resDE$padj < pCutoff & resDE$log2FoldChange > LFCcutoff),]
  sig.down <- resDE[which(resDE$padj < pCutoff & resDE$log2FoldChange < -LFCcutoff),]
  
  # GO analysis for genes of interest
  if (length(intGenes) > 0) { 
    intGenes <- as.character(intGenes)
    sig.up <- resDE[which(resDE$gene_symbol %in% intGenes),]
    sig.down <- resDE[which(resDE$gene_symbol %in% intGenes),]
  }
  ########################################
  if(GO) {
    BPlist <- list()
    df1 <- sig.up
    df2 <- sig.down
    
    geneList1 <- df1[,"log2FoldChange"]
    names(geneList1) <- as.character(df1$gene_symbol)
    geneList1 <- sort(geneList1, decreasing=TRUE)
    
    geneList2 <- df2[,"log2FoldChange"]
    names(geneList2) <- as.character(df2$gene_symbol)
    geneList2 <- sort(geneList2, decreasing=TRUE)
    
    geneLists = c("geneList1","geneList2")
    if (sig.up_only) { geneLists = "geneList1"; caption <- paste0(length(df1$gene_symbol), " up-regulated genes")  }
    if (sig.down_only) { geneLists = "geneList2"; caption <- paste0(length(df2$gene_symbol), " down-regulated genes") }
    
    for (geneList in geneLists) {
      ### GO over-representation test
      df <- eval(parse(text = geneList))
      # Convert gene symbol to Ensembl id
      genes <- resDE[which(resDE$gene_symbol %in% names(df)),"ensembl_gene_id"]
      genes <- genes[!is.na(genes)]
      
      if (geneList == "geneList1") { name <- "sig.up" 
      } else if (geneList == "geneList2") { name <- "sig.down" }
      
      egoBP <- enrichGO(gene          = genes,
                        universe      = resDE$ensembl_gene_id[!is.na(resDE$ensembl_gene_id)],
                        OrgDb         = db,
                        ont           = "BP",
                        pAdjustMethod = "BH",
                        pvalueCutoff  = 0.01,
                        qvalueCutoff  = 0.05,
                        keyType       = "ENSEMBL",
                        readable      = TRUE)
      
      # reduce redundancy of enriched GO terms using 'simplify'
      # https://guangchuangyu.github.io/2015/10/use-simplify-to-remove-redundancy-of-enriched-go-terms/
      egoBP2 <- clusterProfiler::simplify(egoBP, cutoff=0.7, by="p.adjust", select_fun=min)
      
      if (nrow(egoBP2@result) > 0) {
        #p <- enrichplot::dotplot(egoBP2, showCategory=showCategoryNum, font.size = 14) + ggtitle("Biological Process")
        p <- clusterProfiler::emapplot(pairwise_termsim(egoBP2), showCategory = showCategoryNum * 3) + 
          ggtitle(caption) + ggplot2::theme(plot.title = element_text(color = "black", size = 20))
        print(p)
        cowplot::ggsave2(p, file = paste0(outputPath, "/",title,"_GO.BP_EnrichmentMap_",name,".pdf"), width = 7, height = 7)
      }
      BPlist[[name]] <- as.data.frame(egoBP2@result)
    }
  }
  
  ########################################  
  if (KEGG) {
    df1 <- sig.up
    df2 <- sig.down
    
    geneList1 <- df1[,"log2FoldChange"]
    names(geneList1) <- as.character(df1$entrezgene_id)
    geneList1 <- sort(geneList1, decreasing=TRUE)
    geneList1 <- geneList1[!is.na(names(geneList1))] # remove NAs of gene name
    
    geneList2 <- df2[,"log2FoldChange"]
    names(geneList2) <- as.character(df2$entrezgene_id)
    geneList2 <- sort(geneList2, decreasing=TRUE)
    geneList2 <- geneList2[!is.na(names(geneList2))] # remove NAs of gene name
    
    geneLists = c("geneList1","geneList2")
    if (sig.up_only) { geneLists = "geneList1"; caption <- paste0(length(df1$gene_symbol), " up-regulated genes"); titlecolor = "#50A315"  }
    if (sig.down_only) { geneLists = "geneList2"; caption <- paste0(length(df2$gene_symbol), " down-regulated genes"); titlecolor = "#E16A86" }
    
    for (geneList in geneLists) {
      df <- eval(parse(text = geneList))
      
      ## KEGG over-representation test
      p <- clusterProfiler::enrichKEGG(gene         = names(df),
                                       organism     = species,
                                       keyType      = "kegg",
                                       universe     = as.character(resDE$entrezgene_id),
                                       pvalueCutoff = 0.05)
      
      #p <- enrichplot::dotplot(p, showCategory = showCategoryNum)
      p <- clusterProfiler::emapplot(pairwise_termsim(p), showCategory = showCategoryNum * 3, max.overlaps = 100) + 
        ggtitle(caption) + ggplot2::theme(plot.title = element_text(color = titlecolor, size = 20))
      print(p)
    }
  }
  
  ########################################  
  if (Reactome) {
    df1 <- sig.up
    df2 <- sig.down
    
    geneList1 <- df1[,"log2FoldChange"]
    names(geneList1) <- as.character(df1$entrezgene_id)
    geneList1 <- sort(geneList1, decreasing=TRUE)
    geneList1 <- geneList1[!is.na(names(geneList1))] # remove NAs of gene name
    
    geneList2 <- df2[,"log2FoldChange"]
    names(geneList2) <- as.character(df2$entrezgene_id)
    geneList2 <- sort(geneList2, decreasing=TRUE)
    geneList2 <- geneList2[!is.na(names(geneList2))] # remove NAs of gene name
    
    geneLists = c("geneList1","geneList2")
    if (sig.up_only) { geneLists = "geneList1"; caption <- paste0(length(df1$gene_symbol), " up-regulated genes"); titlecolor = "#50A315"  }
    if (sig.down_only) { geneLists = "geneList2"; caption <- paste0(length(df2$gene_symbol), " down-regulated genes"); titlecolor = "#E16A86" }
    
    for (geneList in geneLists) {
      df <- eval(parse(text = geneList))
      ## Pathway Enrichment Analysis
      p <- ReactomePA::enrichPathway(gene          = names(df), 
                                     organism     = species, 
                                     pvalueCutoff = 0.05, 
                                     universe     = as.character(resDE$entrezgene_id), 
                                     readable     = TRUE)
      
      #p <- enrichplot::dotplot(p, showCategory = showCategoryNum)
      p <- clusterProfiler::emapplot(pairwise_termsim(p), showCategory = showCategoryNum * 3, max.overlaps = 100) + 
        ggtitle(caption) + ggplot2::theme(plot.title = element_text(color = titlecolor, size = 20))
      print(p)
    }
  }
  
########################################  
if (internal) {
  df1 <- sig.up
  df2 <- sig.down
  
  geneList1 <- df1[,"log2FoldChange"]
  names(geneList1) <- as.character(df1$entrezgene_id)
  geneList1 <- sort(geneList1, decreasing=TRUE)
  geneList1 <- geneList1[!is.na(names(geneList1))] # remove NAs of gene name
  
  geneList2 <- df2[,"log2FoldChange"]
  names(geneList2) <- as.character(df2$entrezgene_id)
  geneList2 <- sort(geneList2, decreasing=TRUE)
  geneList2 <- geneList2[!is.na(names(geneList2))] # remove NAs of gene name
  
  geneLists = c("geneList1","geneList2")
  if (sig.up_only) { geneLists = "geneList1" }
  if (sig.down_only) { geneLists = "geneList2" }
  
  for (geneList in geneLists) {
    df <- eval(parse(text = geneList))
    # https://yulab-smu.github.io/clusterProfiler-book/chapter7.html
    for (gmtName in c("c5.bp.v7.1")) { # "go_process","nlist","curated","gv","msigdb", metabase_process
      if (gmtName == "gv" | gmtName == "msigdb" | gmtName == "nlist") { 
        fig_width = 12; fig_height = showCategoryNum/2
      } else { fig_width = 10; fig_height = showCategoryNum/2
      }
      if (gmtName == "c5.bp.v7.1" | gmtName == "c5.cc.v7.1" | gmtName == "c5.mf.v7.1") {
        gmtFile <- read.gmt(paste0("<USER_DIR>/annotation/",gmtName,".entrez.gmt"))
        gmtFile$term <- stringr::str_remove(gmtFile$term,"^GO_")
        gmtFile$term <- stringr::str_to_lower((stringr::str_replace_all(gmtFile$term,"_"," ")))
      } else {
        gmtFile <- read.gmt(paste0("<USER_DIR>/annotation/",gmtName,".gmt"))
        gmtFile$term <- sapply(gmtFile$term, function(x) unlist(strsplit(as.character(x),"\\|"))[2]) 
      }
      
      ##########
      egmt <- clusterProfiler::enricher(gene = names(df), # a vector of gene id
                                        universe = as.character(resDE$entrezgene_id), # a vector of gene id
                                        pvalueCutoff = 0.05, # pvalue cutoff
                                        pAdjustMethod = "BH", # one of "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"
                                        minGSSize = 10, # minimal size of genes annotated for testing
                                        maxGSSize = 500, # maximal size of genes annotated for testing
                                        qvalueCutoff = 0.2, # qvalue cutoff
                                        TERM2GENE = gmtFile, # user input annotation of TERM TO GENE mapping, a data.frame of 2 column with term and gene
                                        TERM2NAME = NA)
      p <- enrichplot::dotplot(egmt, showCategory = showCategoryNum)
      print(p)
    }
  }
}
if(return_data & GO){ return (BPlist) }
}
