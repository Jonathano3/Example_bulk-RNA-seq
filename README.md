# Bulk RNA-seq analysis

📌 **Description**  
This repository contains an **example bulk RNA-seq analysis** of curcumin treatment in HCT116 colon cancer cells. It demonstrates bioinformatics skills: data normalization (TMM), differential expression analysis (edgeR), PCA, visualization, and functional enrichment (clusterProfiler). Public dataset: [GEO GSE229613](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE229613).

## Transcriptomic Analysis of Curcumin Treatment in HCT116 Cells

**Analysis report (PDF) is available here:**
<p align="center">
  <a href="report_RNA-seq.pdf" target="_blank">
    <img src="https://img.shields.io/badge/View_Report-PDF-red?style=for-the-badge&logo=adobeacrobat" alt="View Report PDF"/>
  </a>
</p> 

### Experimental Design
- **Control (untreated):** 3 biological replicates  
- **Curcumin-treated:** 3 biological replicates  

Total RNA was sequenced on the Illumina HiSeq 2500 platform, counts were normalized, and differential gene expression was analyzed.

### Script & Requirements 
- The full analysis/figure script is available: [analysis_curcumin.R](analysis_curcumin.R)  
- Requires the following R libraries:  
  - `edgeR` (>= 4.4.2)  
  - `clusterProfiler` (>= 4.14.6)  
  - `org.Hs.eg.db` (>= 3.21)  
  - `ggplot2` (>= 	4.0.0)  
- Tested with **R version 4.5.0**  
- Make sure to install all dependencies before running the script.

<p align="center"> 
    <img src="figure/pipeline.png" width="500" style="margin: 10px;">
</p>

## Analysis

### 1. Data Normalization
TMM (Trimmed Mean of M-values) using `edgeR`  
- Library size bias correction  
  
*By using this code :*
```sh
dge <- calcNormFactors(dge, method = "TMM")
```
### 2. PCA Analysis

Principal Component Analysis (PCA) was performed.
- visualize sample clustering
  
Using this code:
```sh
logCPM <- cpm(dge, log = TRUE)
res_pca <- prcomp(t(logCPM), scale. = FALSE)
pca_df <- as.data.frame(res_pca$x)
pca_df$Sample <- rownames(pca_df)
pca_df$Group <- ifelse(grepl("ctrl", pca_df$Sample), "Control", "Curcumin")
``` 
### 3. Differential Expression Analysis
Differential analysis includes: 
- Generalized linear models (GLM) with negative binomial distribution  
- Likelihood Ratio Test for model coefficients  
- Significant DEGs defined as:  
  - |log2FC| > 1  
  - FDR < 0.05  
*By using this code :*
```sh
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

```

### 4. Functional Enrichment
Over-Representation Analysis (ORA) using `clusterProfiler`  
- Gene Ontology (GO) Biological Processes (BP) database  
*By using this code :*
```sh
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
```

## Key Results

- **Normalization:** TMM reduced sample dispersion  
<p align="center"> 
    <img src="figure/normalisation.png" width="500" style="margin: 10px;">
</p>

- **PCA:** Clear separation between treated and control samples
<p align="center"> 
    <img src="figure/PCA.png" width="500" style="margin: 10px;">
</p>

- **Differential analysis:** 13,797 genes analyzed, 4,936 DEGs  
  - 2,182 upregulated, 2,755 downregulated  
  - All the DEG are availiable on [tab_DEG.tsv](tab_DEG.tsv), an examples:  
    
    | Gene ID | Gene Name | log2FC | FDR | Regulation |
    |---------|-----------|--------|-----|------------|
    | ENSG00000173110 | HSPA6 | +12.66 | 8.7e-142 | ↑ Curcumin |
    | ENSG00000176595 | KBTBD11 | -10.13 | 2.7e-14 | ↓ Curcumin |
    | ENSG00000204388 | HSPA1B | +9.93 | 1.3e-25 | ↑ Curcumin |

<p align="center"> 
    <img src="figure/volcano.png" width="500" style="margin: 10px;">
    <img src="figure/heatmap_clustered.png" width="500" style="margin: 10px;">
</p>

- **Functional enrichment:**  
  - 317 downregulated processes (e.g., in utero embryonic development, canonical Wnt signaling)  
  - 137 upregulated processes (e.g., cytoplasmic translation, cellular respiration)  
  - Example of key genes that can be identified as candidate genes: NOTCH1, NOTCH2, WNT6, SOX4  
<p align="center"> 
    <img src="figure/dot_sea_less_express.png" width="300" style="margin: 10px;">
    <img src="figure/dot_sea_more_express.png" width="300" style="margin: 10px;">
</p>
<p align="center"> 
    <img src="figure/dot_network_less.png" width="300" style="margin: 10px;">
    <img src="figure/dot_network_more.png" width="300" style="margin: 10px;">
</p>

