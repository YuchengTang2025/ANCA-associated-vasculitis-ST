######################cell type DEGs & pathways#################################
#Differential expressed genes for integrated sample
Idents(integrated_kidney) <- "celltype"
#With MAST
covars <- c("nCount_Spatial", "patients")
levels(integrated_kidney)
DefaultAssay(integrated_kidney) <- "Spatial"
allmarkers<- FindAllMarkers(integrated_kidney, test.use = "MAST", latent.vars = covars)
allmarkers_up <- allmarkers %>% filter(p_val_adj <= 0.05, avg_log2FC >= 0.25)
allmarkers_up %>%
  group_by(cluster) %>%
  top_n(n = 20, wt = avg_log2FC) -> top20
table(allmarkers_up$cluster)

integrated_kidney <- integrated_kidney %>% 
  NormalizeData(verbose = FALSE) %>%
  FindVariableFeatures(verbose = FALSE) %>%
  ScaleData() 
#Do Heatmap for top 20 cell type DEGs
cols <- c('PT' = '#006DDBFF',
          'TAL' = '#1BA3C6FF', 
          'CT' = '#428F4DFF',
          'CT/PC' = '#98D687FF',
          'CT/IC' = '#9FDAB6FF',
          'Glo' = '#FFD700FF',
          'IM/Fib' = '#EB73B3FF',
          'vEC/VSMC'='#A26DC2FF',
          'Myo'='#E03426FF',
          'mixed tubules' = 'lightgrey') 
DoHeatmap(integrated_kidne, features = top20$gene, group.colors = cols) +
  scale_fill_gradientn(colors = c("#285291FF", "white", "#91181EFF")) +
  guides(color = "none")
##########functional analysis_each cell type_Clusterprofiler####################
library(Seurat)
library(dplyr)
library(tibble)
library(clusterProfiler)
library(org.Hs.eg.db)
library(igraph)
library(enrichplot)
#loading data
#p_val_adj <= 0.05, avg_log2FC >= 0.25
all_DEGs <- allmarkers_up
unique(all_DEGs$cluster)
#IM/Fib;Myo;Glo;vEC/VSMC;PT;TAL;DCT;CT/PC;CT/IC;mixed tubules
#IM/Fib as a example
IM_DEG <- all_DEGs %>% filter(cluster == "IM/Fib") 
IM_DEG <- IM_DEG$gene
IM_eg <- bitr(IM_DEG, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
IM_BP_enrich <- enrichGO(gene    = IM_eg[,2],
                         OrgDb         = org.Hs.eg.db,
                         ont           = "BP",
                         pAdjustMethod = "BH",
                         pvalueCutoff  = 0.05,
                         minGSSize = 10,
                         readable      = TRUE)
IM_BP_enrich <- pairwise_termsim(IM_BP_enrich)
IM_BP_enrich_sim  <- clusterProfiler::simplify(IM_BP_enrich, cutoff=0.6, by="p.adjust", select_fun=min)

IM_BP_enrich_sim@result = IM_BP_enrich_sim@result %>% filter(qvalue <= 0.05) #BH <= 0.05
IM_BP_enrich_res  <- IM_BP_enrich_sim@result
#heatmap: Top 5 enriched pathways from cell type DEGs
#organized top 5 pathways of each cell types from previous clusterprofiler ORA analysis
library(pheatmap)
top5_path <- read.csv("/Top5_pathway.csv", row.names = "pathways")
colnames(top5_path)[4] <- "CT/PC"
colnames(top5_path)[5] <- "CT/IC"
colnames(top5_path)[7] <- "IM/Fib"
colnames(top5_path)[8] <- "vEC/VSMC"
colnames(top5_path)[10] <- "mixed tubules"
celltype <- data.frame(celltype = colnames(top5_path))
row.names(celltype) <- colnames(top5_path)
annoCol<-list(celltype=(c('PT' = '#006DDBFF',
                          'TAL' = '#1BA3C6FF', 
                          'DCT' = '#428F4DFF',
                          'CT/PC' = '#98D687FF',
                          'CT/IC' = '#9FDAB6FF',
                          'Glo' = '#FFD700FF',
                          'IM/Fib' = '#EB73B3FF',
                          'vEC/VSMC'='#A26DC2FF',
                          'Myo'='#E03426FF',
                          'mixed tubules' = 'lightgrey')))
p <- pheatmap(top5_path, 
              annotation_col = celltype, 
              annotation_colors = annoCol, 
              #scale='column',
              cluster_rows=FALSE, 
              cluster_cols=FALSE, 
              show_colnames = F,
              border_color=NA,
              color = colorRampPalette(c("#FAEEF2", "#C21B3BFF"))(50))

