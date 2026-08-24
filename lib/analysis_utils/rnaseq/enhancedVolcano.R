# Title  : enhancedVolcano.R
# Role   : associated code sourced by the analysis scripts
# Purpose: EnhancedVolcano plotting wrappers.
# Author : Zhongyi Wang <zhongyi.wang@novartis.com>
# Date   : 2026-07-28
# Note   : Internal filesystem paths were replaced with placeholders
#          (<PROJECT_DIR>, <RAW_DATA_DIR>, <ANALYSIS_UTILS>, <PIPELINE_DIR>,
#          <SEQ_RUN>, <USER_DIR>, <HOME>) for public release.
### EnhancedVolcano
EnhancedVolcano <- function(res = NULL, title = "noName", IntGenes = NULL, pCutoff = 0.01, max_overlaps = 50,
                            LFCcutoff = 0, nGenes = 10, textSize = 10, ycap = "NA") {
  set.seed(123)
  # https://www.bioconductor.org/packages/release/bioc/vignettes/EnhancedVolcano/inst/doc/EnhancedVolcano.html
  res <- as.data.frame(res)
  
  res.up <- res[which(res$log2FoldChange > LFCcutoff & res$padj < pCutoff),]
  res.down <- res[which(res$log2FoldChange < -LFCcutoff & res$padj < pCutoff),]
  top.up.genes <- rownames(head(res.up[order(res.up$padj),],nGenes))
  top.down.genes <- rownames(head(res.down[order(res.down$padj),],nGenes))
  sigGenes <- c(top.up.genes,top.down.genes)
  if (length(IntGenes)>0) { IntGenes <- IntGenes } else { IntGenes <- sigGenes }
  
  df <- res
  df$Group = "NS"
  df$Group[which(rownames(df) %in% rownames(res.up))] = "Sig.Up"
  df$Group[which(rownames(df) %in% rownames(res.down))] = "Sig.Down"
  
  df$NAME <- rownames(df)
  df$Group <- factor(df$Group, levels = c("NS", "Sig.Up", "Sig.Down"))
  
  library(ggrepel)
  # making the classic theme the default #https://www.statworx.com/de/blog/using-themes-in-ggplot2/
  theme_set(theme_classic())
  df <- df %>% arrange(Group)
  p <- ggplot(df, aes(x = log2FoldChange, y = as.numeric(pmin(-log10(padj),ycap)))) + # x = pmax(-5,pmin(log2FoldChange,5)), y = pmin(-log10(padj),30)
    geom_point(aes(color = Group), size = textSize/10, alpha = 1) +
    xlab(bquote(~Log[2]~ 'fold change')) + ylab(bquote(~-Log[10]~italic(P))) +
    #geom_vline(xintercept = c(-LFCcutoff, LFCcutoff), linetype = 2, color="grey50", size = 0.5) +
    geom_hline(yintercept = -log10(pCutoff), linetype = 2, color="grey50", linewidth = 0.5) +
    ggrepel::geom_text_repel(aes(label=ifelse(NAME %in% IntGenes, NAME,'')), max.overlaps = max_overlaps, seed = 42,
                             box.padding = 0.25, point.padding = 1e-06, size = 1.7, nudge_x = 0, nudge_y = 0,
                             min.segment.length = 0, segment.size  = 0.2, segment.color = 'grey50', colour = "black") +
    # ggrepel::geom_text_repel(aes(label=ifelse(NAME %in% top.up.genes, NAME,'')),
    #                          box.padding = 0.25, point.padding = 1e-06, size = textSize/4, nudge_x = 0, nudge_y = 0, 
    #                          min.segment.length = 0, segment.size  = 0.2, segment.color = 'grey50', colour = "#50A315") +
    # ggrepel::geom_text_repel(aes(label=ifelse(NAME %in% top.down.genes, NAME,'')),
    #                          box.padding = 0.25, point.padding = 1e-06, size = textSize/4, nudge_x = 0, nudge_y = 0, 
    #                          min.segment.length = 0, segment.size  = 0.2, segment.color = 'grey50', colour = "#E16A86") +
    scale_color_manual(values=c("grey30","#50A315","#E16A86")) +
    theme(legend.position = "top", legend.key.size = unit(0.2, "cm"),
          legend.text=element_text(colour="black",size=textSize), legend.title=element_text(colour="black",size=textSize+1,face="bold"), 
          axis.text=element_text(colour="black",size=textSize), axis.title=element_text(colour="black",size=textSize+1,face="bold"))
  return(p)
}

EnhancedVolcanoDESeq2 <- function(res = "", title = "", IntGenes = "", pCutoff = 0.01, LFCcutoff = 0, nGenes = 10, width = 4, height = 5) {
  library(dplyr)
  set.seed(123)
  # https://www.bioconductor.org/packages/release/bioc/vignettes/EnhancedVolcano/inst/doc/EnhancedVolcano.html
  res <- as.data.frame(res); df <- res
  res.up <- res[which(res$log2FoldChange > LFCcutoff),]
  res.down <- res[which(res$log2FoldChange < -LFCcutoff),]
  res.up_names <- rownames(head(res.up[order(res.up$padj),],nGenes))
  res.down_names <- rownames(head(res.down[order(res.down$padj),],nGenes))
  sigGenes <- c(res.up_names, res.down_names)
  if (length(IntGenes)>1) { IntGenes <- IntGenes } else { IntGenes <- sigGenes }

  df$Group = "NS"
  df$Group[which(abs(df$log2FoldChange) > LFCcutoff & df$padj > pCutoff)] = "LFC"
  df$Group[which(abs(df$log2FoldChange) < LFCcutoff & df$padj < pCutoff)] = "FDR"
  df$Group[which(abs(df$log2FoldChange) > LFCcutoff & df$padj < pCutoff)] = "LFC_FDR"
  
  df$NAME <- rownames(df)
  df$Group <- factor(df$Group, levels = c("NS", "LFC", "FDR", "LFC_FDR"))
  
  pdf(paste0("out/EnhancedVolcano_",title,".pdf"), width = width, height = height)
  library(ggrepel)
  # making the classic theme the default #https://www.statworx.com/de/blog/using-themes-in-ggplot2/
  theme_set(theme_classic())
  
  p <- ggplot(df %<>% dplyr::arrange(desc(Group)), aes(x = log2FoldChange, y = -log10(padj))) +   # x = pmax(-5, pmin(log2FoldChange, 5))
    geom_point(aes(color = Group), size = 2, alpha = 0.75) +
    xlab(bquote(~Log[2]~ 'fold change')) + ylab(bquote(~-Log[10]~italic(P))) +
    geom_vline(xintercept = c(-LFCcutoff,LFCcutoff), linetype = 2, color="grey50") + 
    geom_hline(yintercept = -log10(pCutoff), linetype = 2, color="grey50") +
    ggrepel::geom_text_repel(aes(label=ifelse(NAME %in% IntGenes, NAME,'')),  # geom_label_repel OR geom_text_repel
                             box.padding = 0.25, point.padding = 0.25, size = 2.8, nudge_x = 0, nudge_y = 0,
                             segment.size  = 0.2, segment.color = 'grey50') +
    scale_color_manual(values=c("grey30","forestgreen","royalblue","red2")) +
    theme(legend.position = "top", legend.box.background = element_rect(), legend.box.margin = margin(2,2,2,2), 
          axis.text=element_text(size=9), axis.title=element_text(size=11,face="bold"))
  print(p)
  dev.off()
}

#####################################################################################################################
EnhancedVolcanoEdgeR <- function(toptable, NominalCutoff, AdjustedCutoff, LabellingCutoff, FCCutoff, main) {
    # https://www.biostars.org/p/282295/
    toptable$Significance <- "NS"
    toptable$Significance[(abs(toptable$logFC) > FCCutoff)] <- "FC"
    toptable$Significance[(toptable$FDR<AdjustedCutoff)] <- "FDR"
    toptable$Significance[(toptable$FDR<AdjustedCutoff) & (abs(toptable$logFC)>FCCutoff)] <- "FC_FDR"
    table(toptable$Significance)
    toptable$Significance <- factor(toptable$Significance, levels=c("NS", "FC", "FDR", "FC_FDR"))
    
    plot <- ggplot(toptable, aes(x=logFC, y=-log10(FDR))) +
    
    #Add points:
    #   Colour based on factors set a few lines up
    #   'alpha' provides gradual shading of colour
    #   Set size of points
    geom_point(aes(color=factor(Significance)), alpha=1/2, size=0.8) +
    
    #Choose which colours to use; otherwise, ggplot2 choose automatically (order depends on how factors are ordered in toptable$Significance)
    scale_color_manual(values=c(NS="grey30", FC="forestgreen", FDR="royalblue", FC_FDR="red2"), labels=c(NS="NS", FC=paste("LogFC>|", FCCutoff, "|", sep=""), FDR=paste("FDR Q<", AdjustedCutoff, sep=""), FC_FDR=paste("FDR Q<", AdjustedCutoff, " & LogFC>|", FCCutoff, "|", sep=""))) +
    
    #Set the size of the plotting window
    theme_bw(base_size=24) +
    
    #Modify various aspects of the plot text and legend
    theme(legend.background=element_rect(),
    plot.title=element_text(angle=0, size=12, face="bold", vjust=1),
    
    panel.grid.major=element_blank(),   #Remove gridlines
    panel.grid.minor=element_blank(),   #Remove gridlines
    
    axis.text.x=element_text(angle=0, size=12, vjust=1),
    axis.text.y=element_text(angle=0, size=12, vjust=1),
    axis.title=element_text(size=12),
    
    #Legend
    legend.position="top",          #Moves the legend to the top of the plot
    legend.key=element_blank(),     #removes the border
    legend.key.size=unit(0.5, "cm"),    #Sets overall area/size of the legend
    legend.text=element_text(size=8),   #Text size
    title=element_text(size=8),     #Title text size
    legend.title=element_blank()) +     #Remove the title
    
    #Change the size of the icons/symbols in the legend
    guides(colour = guide_legend(override.aes=list(size=2.5))) +
    
    #Set x- and y-axes labels
    xlab(bquote(~Log[2]~ "fold change")) +
    ylab(bquote(~-Log[10]~adjusted~italic(P))) +
    
    #Set the axis limits
    #xlim(-6.5, 6.5) +
    #ylim(0, 100) +
    
    #Set title
    ggtitle(main) +
    
    #Tidy the text labels for a subset of genes
    geom_text(data=subset(toptable, FDR<LabellingCutoff & abs(logFC)>FCCutoff),
    aes(label=rownames(subset(toptable, FDR<LabellingCutoff & abs(logFC)>FCCutoff))),
    size=2.25,
    #segment.color="black", #This and the next parameter spread out the labels and join them to their points by a line
    #segment.size=0.01,
    check_overlap=TRUE,
    vjust=1.0) +
    
    #Add a vertical line for fold change cut-offs
    geom_vline(xintercept=c(-FCCutoff, FCCutoff), linetype="longdash", colour="black", size=0.4) +
    
    #Add a horizontal line for P-value cut-off
    geom_hline(yintercept=-log10(AdjustedCutoff), linetype="longdash", colour="black", size=0.4)
    
    return(plot)
}

#####################################################################################################################
# pdf(paste0("out/EnhancedVolcano_",title,".pdf"), width = 5, height = 7)
# EnhancedVolcano(res1,
#                 lab = rownames(res1),
#                 x = 'log2FoldChange',
#                 y = 'padj',
#                 selectLab = IntGenes,
#                 #xlim = c(-4,4),
#                 #ylim = c(0,6),
#                 xlab = bquote(~Log[2]~ 'fold change'),
#                 axisLabSize = 14,
#                 title = paste(case, "versus", reference, sep = " "),
#                 subtitle = "",
#                 caption = "",
#                 titleLabSize = 14,
#                 pCutoff = pCutoff,
#                 FCcutoff = LFCcutoff,
#                 transcriptPointSize = 2.0,
#                 transcriptLabSize = 2.5,
#                 transcriptLabCol = 'black',
#                 transcriptLabFace = 'plain', # 'bold'
#                 boxedlabels = FALSE,
#                 colAlpha = 3/4,
#                 legend=c('NS','Log2FC','padj','padj & Log2FC'),
#                 # c("grey30","grey30","grey30","red2") OR c("grey30","forestgreen","royalblue","red2")
#                 col = c("grey30","forestgreen","royalblue","red2"),
#                 legendPosition = 'top',
#                 legendLabSize = 12,
#                 legendIconSize = 2.0,
#                 drawConnectors = TRUE,
#                 widthConnectors = 0.3,
#                 colConnectors = 'grey20',
#                 gridlines.major = FALSE,
#                 gridlines.minor = FALSE)
# dev.off()
