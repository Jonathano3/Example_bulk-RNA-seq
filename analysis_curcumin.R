#library
library(dplyr)
library(tidyr)
library(ggplot2)
library(edgeR)
library(reshape2)
library(ggforce)
library(patchwork)
library(org.Hs.eg.db)
library(clusterProfiler)
library(pheatmap)


#load data
setwd("C:/Users/Jonathan/OneDrive/Bureau/genosplice")
data <- read.table("C:/Users/Jonathan/OneDrive/Bureau/genosplice/GSE229613_gene_count_1.txt", sep = "", header = TRUE)

#normalisation
metadata <- data.frame(
  sample = names(data[3:8]),
  condition = factor(c("control","control","control","curcumin" ,"curcumin" ,"curcumin"))
)
dge <- DGEList(data[3:8], group = metadata$condition)
dge <- calcNormFactors(dge, method = "TMM")


#visu normalisation
#before
dge_before <- DGEList(data[3:8], group = metadata$condition)
logCPM_before <- cpm(dge_before, log = TRUE)
df_before <- melt(logCPM_before)
colnames(df_before) <- c("Gene", "Sample", "logCPM")
df_before$Norm <- "before"

#after normalisation
logCPM <- cpm(dge, log = TRUE)
df <- melt(logCPM)
colnames(df) <- c("Gene", "Sample", "logCPM")
df$Norm <- "after"
df_combined <- rbind(df_before, df)


ggplot(df_combined, aes(x = Sample, y = logCPM, fill = Norm)) +
  geom_boxplot(position = "identity", alpha = 0.4, width = 0.6) +
  theme_minimal() +
  labs(title = "Samples before and after normalization (TMM)",
       y = "log2(CPM)", x = "Sample") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.title = element_text(face = "bold", size = 10))

#pca
res_pca <- prcomp(t(logCPM), scale. = FALSE)
pca_df <- as.data.frame(res_pca$x)
pca_df$Sample <- rownames(pca_df)
pca_df$Group <- ifelse(grepl("ctrl", pca_df$Sample), "Control", "Curcumin")

#plot

ggplot(pca_df, aes(x = PC1, y = PC2, label = Sample, color = Group)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, show.legend = FALSE) +
  ggforce::geom_mark_ellipse(aes(fill = Group, color = Group, label = Group), expand = 0.01) +
  theme_minimal() +
  labs(title = "PCA of normalised samples",
       x = paste0("PC1 (", round(summary(res_pca)$importance[2,1]*100, 1), "%)"),
       y = paste0("PC2 (", round(summary(res_pca)$importance[2,2]*100, 1), "%)")) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.position = 'bottom',
    legend.title = element_text(face = "bold", size = 14)
  ) 

#differential analysis
#variance for normalisation with size

keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes=FALSE]
design <- model.matrix(~condition, data=metadata)
colnames(design) <- c("Intercept", "curcumin")
dge <- estimateDisp(dge, design)
GLM <- glmFit(dge, design)
test_vraisemblance <- glmLRT(GLM, coef="curcumin")
results <- topTags(test_vraisemblance, n=Inf)$table
results$Significant <- ifelse(
  results$FDR < 0.05,
  ifelse(
    results$logFC < -1,
    "less expressed with curcumin treatment",
    ifelse(
      results$logFC > 1,
      "more expressed with curcumin treatment",
      "Non significatif"
    )
  ),
  "Non significatif"
)

#tab DEG
gene_results <- results[results$Significant != "Non significatif",]
gene_names_id <- rownames(gene_results)
gene_name <- data[gene_names_id,]
gene_list<-cbind(gene_name,gene_results)

tab_DEG<-gene_list[c("gid","gname","Significant","logFC","FDR")]
write.table(tab_DEG, file = "tab_DEG.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

#plot volcano
n_more <- sum(results$Significant == "more expressed with curcumin treatment")
n_less <- sum(results$Significant == "less expressed with curcumin treatment")
n_nonsig <- sum(results$Significant == "Non significatif")

ggplot(results, aes(x = logFC, y = -log10(FDR), color = Significant)) +
  geom_point(alpha = 0.8, size = 1) +
  scale_color_manual(
    values = c("more expressed with curcumin treatment" = "salmon",
               "less expressed with curcumin treatment" = "steelblue",
               "Non significatif" = "grey"),
    labels = c(
      paste0("Less expressed with ","\n", "curcumin treatment (", n_less, ")"),
      paste0("More expressed with ","\n", "curcumin treatment (", n_more, ")"),
      paste0("Non significatif (", n_nonsig, ")"))) +
  theme_minimal() +
  labs(title = "Volcano Plot - Differential analysis",
       x = "log2(Fold Change)",
       y = "-log10(FDR)",
       color = "Legend") + 
  theme(legend.key.height = unit(2, "lines"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
        legend.title = element_text(face = "bold", size = 10)) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black")

#plot heatmap
selected_genes <- rownames(gene_list)
heatmap_mat <- logCPM[selected_genes, ]


annotation_col <- data.frame(Group = metadata$condition)
rownames(annotation_col) <- colnames(heatmap_mat)

pheatmap(heatmap_mat,
         annotation_col = annotation_col,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         show_rownames = FALSE,
         scale = "row",
         color = colorRampPalette(c("steelblue", "white", "salmon"))(100),
         fontsize = 10,
         main = "Heatmap des gènes différentiellement exprimés")


## fonctional enrichment

# Enrichment (mix with molecular,biological,cellular)
sea_gene_less_express <- enrichGO(
  gene = gene_list[,1][gene_list$Significant == "less expressed with curcumin treatment"], 
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENSEMBL",     
  ont           = "BP",
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  readable      = TRUE
)
sea_gene_more_express <- enrichGO(
  gene = gene_list[,1][gene_list$Significant == "more expressed with curcumin treatment"], 
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENSEMBL",     
  ont           = "BP",
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  readable      = TRUE
)

#plot
fc_less <- gene_list$logFC[gene_list$Significant == "less expressed with curcumin treatment"]
names(fc_less) <- gene_list[,1][gene_list$Significant == "less expressed with curcumin treatment"]
fc_more <- gene_list$logFC[gene_list$Significant == "more expressed with curcumin treatment"]
names(fc_more) <- gene_list[,1][gene_list$Significant == "more expressed with curcumin treatment"]


dot_sea_less_express <- dotplot(sea_gene_less_express, showCategory = 10) + 
  ggtitle("Enriched function for genes less expresed with curcumin treatment ") +
  theme(plot.title = element_text(face = "bold", size = 15))
dot_sea_more_express <- dotplot(sea_gene_more_express, showCategory = 10) + 
  ggtitle("Enriched function for genes more expresed with curcumin treatment ") +
  theme(plot.title = element_text(face = "bold", size = 15))

network_sea_less_express <- cnetplot(sea_gene_less_express, categorySize="pvalue", foldChange=fc_less, cex_label_category = 1.5, cex_label_gene = 0.2)
network_sea_more_express <- cnetplot(sea_gene_more_express, categorySize="pvalue", foldChange=fc_more, cex_label_category = 1.5, cex_label_gene = 0.2)

ggsave(filename = "dot_sea_more_express.png",
       plot = dot_sea_more_express,
       width = 10, height = 8, dpi = 300)
ggsave(filename = "dot_sea_less_express.png",
       plot = dot_sea_less_express,
       width = 10, height = 8, dpi = 300)


ggsave(filename = "dot_network_more.png",
       plot = network_sea_more_express,
       width = 10, height = 8, dpi = 300)
ggsave(filename = "dot_network_less.png",
       plot = network_sea_less_express,
       width = 10, height = 8, dpi = 300)