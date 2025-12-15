######################adult AAV transcriptomic dataset##########################
#loading packages
library(Seurat)
library(dplyr)
library(ggplot2)
library(cowplot)
library(ggrepel)
#loading data
adult_AAV <- readRDS("/AAV_ref.rds") #adult (GSE250138)
pediatric_AAV <- readRDS("/integrated_kidney.rds")

DefaultAssay(AAV) <- "RNA"
adult_AAV <- NormalizeData(adult_AAV, normalization.method = "LogNormalize", scale.factor = 10000)
adult_AAV <- FindVariableFeatures(adult_AAV, selection.method = "vst", nfeatures = 2000)
adult_AAV <- ScaleData(adult_AAV)
adult_AAV <- RunPCA(adult_AAV)

#transfer pediatric_AAV cell types to adult_AAV
pediatric_AAV <- FindVariableFeatures(pediatric_AAV, selection.method = "vst", nfeatures = 2000)
var.features <- intersect(VariableFeatures(pediatric_AAV), VariableFeatures(adult_AAV))
anchors <- FindTransferAnchors(reference = pediatric_AAV,
                               query = adult_AAV,
                               features = var.features,
                               normalization.method = "LogNormalize",
                               dims = 1:30)
predictions <- TransferData(
  anchorset = anchors,
  refdata = pediatric_AAV$celltype,
  dims = 1:30
)
adult_AAV <- AddMetaData(adult_AAV, metadata = predictions)
head(adult_AAV@meta.data[, c("predicted.id", "prediction.score.max","cluster_annot")])
#calculate number of transfered cells
meta_AAV <- adult_AAV@meta.data
colnames(meta_AAV)
CTRL <- meta_AAV %>% filter(.data$Condition == "CTRL")
table(CTRL$cluster_annot, CTRL$predicted.id)
ANCA <- meta_AAV %>% filter(.data$Condition == "ANCA")
table(ANCA$cluster_annot, ANCA$predicted.id)
#correlation
predictions <- table(adult_AAV$cluster_annot, adult_AAV$predicted.id)
predictions <- predictions/rowSums(predictions)
predictions <- as.data.frame(predictions)
ggplot(predictions, aes(Var1, Var2, fill = Freq)) + geom_tile() + scale_fill_gradient(name = "Fraction of cells",
                                                                                      low = "#FFF4EEFF", high = "#E85A0BFF") + xlab("Cell type annotation") + ylab("Predicted cell type label") +
  theme_cowplot() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
#######################Adult AAV vs. adult control##############################
#subset Glo_CTRL
adult_CTRL_Glo <- subset(adult_AAV,
                         subset = Condition == "CTRL" &
                           cluster_annot == "Normal glomerular" &
                           predicted.id == "Glo") 

#subset Glo_AAV
adult_AAV_Glo <- subset(adult_AAV,
                        subset = Condition == "ANCA" &
                          predicted.id == "Glo")
adult_AAV_Glo <- subset(adult_AAV_Glo,
                        subset = cluster_annot == "Normal glomerular"|cluster_annot == "Inflamed glomerular" )
#combined to do DEG analysis
adult_Glo_combined <- merge(
  x = adult_CTRL_Glo,
  y = adult_AAV_Glo,
  project = "adult_Glo"
)
#MAST DEGs
covars <- c("Sample")
Idents(adult_Glo_combined) <- "Condition"
levels(adult_Glo_combined)
DefaultAssay(adult_Glo_combined) <- "RNA"
adult_Glo_DEGs <- FindMarkers(adult_Glo_combined, ident.1="ANCA", ident.2 = "CTRL",
                              test.use = "MAST")
#threshold
adult_Glo_up <- adult_Glo_DEGs %>% filter(p_val_adj <= 0.05, avg_log2FC >= 0.25)
adult_Glo_down <- adult_Glo_DEGs %>% filter(p_val_adj <= 0.05, avg_log2FC <= -0.25)

#same for vEC/VSMC
#subset vEC_CTRL
#adult_CTRL_vEC <- subset(adult_AAV,
#                         subset = Condition == "CTRL" &
#                           predicted.id == "vEC/VSMC" &
#                           cluster_annot == "Tubulointerstitial/Vessels")
#subset vEC_AAV
#adult_AAV_vEC <- subset(adult_AAV,
#                        subset = Condition == "ANCA" &
#                          predicted.id == "vEC/VSMC" &
#                          cluster_annot == "Tubulointerstitial/Vessels")
###########################child AAV vs. child control##########################
#child AAV vs. child control
child_Glo <- subset(pediatric_AAV,
                    subset = celltype == "Glo")
table(child_Glo@meta.data$celltype,child_Glo@meta.data$orig.ident)
child_Glo$condition <- ifelse(child_Glo$orig.ident %in% c("aav1", "aav2"), "AAV", child_Glo$orig.ident)
table(child_Glo$condition)
#MAST DEGs
covars <- c("patients")
Idents(child_Glo) <- "condition"
levels(child_Glo)
DefaultAssay(child_Glo) <- "Spatial"
child_Glo_DEGs <- FindMarkers(child_Glo, ident.1="AAV", ident.2 = "ctrl",
                              test.use = "MAST")
#threshold
child_Glo_up <- child_Glo_DEGs %>% filter(p_val_adj <= 0.05, avg_log2FC >= 0.25)
child_Glo_down <- child_Glo_DEGs %>% filter(p_val_adj <= 0.05, avg_log2FC <= -0.25)
#same for vEC/VSMC
#child_vEC <- subset(pediatric_AAV,
#                    subset = celltype == "vEC/VSMC")

##################systematic compare pediatric and adult groups#################
#############################venn plot##########################################
#loading package
library(VennDiagram)
#Glo for example
#remove ribo
rp_pattern <- "^RP[SL][[:digit:]]"
adult_Glo_f <- adult_Glo[!grepl(rp_pattern, adult_Glo$X), ]
child_Glo_f <- child_Glo[!grepl(rp_pattern, child_Glo$X), ]
#threshold
adult_Glo_f <- adult_Glo_f %>%
  filter(p_val_adj <= 0.05, avg_log2FC >= 0.5 | avg_log2FC <= -0.5)
child_Glo_f <- child_Glo_f %>%
  filter(p_val_adj <= 0.05, avg_log2FC >= 0.5 | avg_log2FC <= -0.5)
#gene names
child_genes <- child_Glo_f$X
adult_genes <- adult_Glo_f$X

venn_plot <- venn.diagram(
  x = list(Children = child_genes, Adults = adult_genes),  
  category.names = c("Children", "Adults"),  
  filename = NULL,  
  cat.pos = c(0, 0),  
  cat.cex = 1.2, 
  cex = 1.5,  
  fill = c("#8BC163FF", "#4B8AD6FF"), 
  alpha = 0.5,  
  fontfamily = "sans", 
  cat.fontfamily = "sans", 
  margin = 0.1,  
  fixed = TRUE,  
  euler.d = FALSE,  
  scaled = FALSE 
)
grid.draw(venn_plot)
dev.off()
################################scatter plots###################################
#Glo for example
#take intersection
common_genes <- intersect(child_Glo_f$X, adult_Glo_f$X)
child_Glo_common <- child_Glo_f[child_Glo_f$X %in% common_genes, ]
adult_Glo_common <- adult_Glo_f[adult_Glo_f$X %in% common_genes, ]
#merge adult and child
merged_data <- merge(child_Glo_common, adult_Glo_common, by = "X", suffixes = c("_child", "_adult"))
#Spearman
correlation_result <- cor.test(
  merged_data$avg_log2FC_child,
  merged_data$avg_log2FC_adult,
  method = "spearman" 
)
print(paste("Spearman Rho:", round(correlation_result$estimate, 3)))
print(paste("P-value:", format.pval(correlation_result$p.value, digits = 3)))

#calculate max_log2FC & log2FC_diff_ratio
merged_data$max_log2FC <- pmax(abs(merged_data$avg_log2FC_child), abs(merged_data$avg_log2FC_adult))
merged_data$log2FC_diff_ratio <- abs(merged_data$avg_log2FC_child - merged_data$avg_log2FC_adult) / pmax(abs(merged_data$avg_log2FC_child), abs(merged_data$avg_log2FC_adult))
#threshold
filtered_data <- merged_data[merged_data$log2FC_diff_ratio < 0.3, ]
#top_5_max & top_5_min DEGs
top_5_max_pos_expr <- filtered_data[filtered_data$avg_log2FC_child > 0 & filtered_data$avg_log2FC_adult > 0, ]
top_5_max_pos_expr <- top_5_max_pos_expr[order(-pmax(top_5_max_pos_expr$avg_log2FC_child, top_5_max_pos_expr$avg_log2FC_adult)), ][1:5, ]
top_5_min_neg_expr <- filtered_data[filtered_data$avg_log2FC_child < 0 & filtered_data$avg_log2FC_adult < 0, ]
top_5_min_neg_expr <- top_5_min_neg_expr[order(pmin(top_5_min_neg_expr$avg_log2FC_child, top_5_min_neg_expr$avg_log2FC_adult)), ][1:5, ]
#common DEGs (from Fig. 3; fig. S7)
common_genes <- c("COL3A1", "COL1A2","FTH1","COL8A1", "COL16A1","FBN1","C3",
                  "VIM","MT2A", "TNFRSF12A","CRLF1","FOXO3","SLC12A1","JUP","KRT16") #Glo
common_genes <- c("C1R","C3","C1S","SERPING1","PROS1","CEBPD","BCL6","JUNB","XAF1","LRP1","FTH1",
                  "LUM","VCAN","CTSS","IGFBP7","SLC12A3")#vEC/VSMC
#up
common_expr <- merged_data[merged_data$avg_log2FC_child > 0 & merged_data$avg_log2FC_adult > 0, ]
common_up <- common_expr[common_expr$X %in% common_genes, ]
#down
common_expr <- merged_data[merged_data$avg_log2FC_child < 0 & merged_data$avg_log2FC_adult < 0, ]
common_down <- common_expr[common_expr$X %in% common_genes, ]
#max and min
merged_data$gene_type <- "Other" 
merged_data$gene_type[merged_data$X %in% top_5_max_pos_expr$X] <- "Max Expression (Pos)"
merged_data$gene_type[merged_data$X %in% top_5_min_neg_expr$X] <- "Min Expression (Neg)"
merged_data$gene_type[merged_data$X %in% common_up$X] <- "Common (Pos)"
merged_data$gene_type[merged_data$X %in% common_down$X] <- "Common (Neg)"
#genes to label
genes_to_label_plot <- rbind(
  top_5_max_pos_expr, 
  top_5_min_neg_expr,
  common_up,
  common_down
)
#Direction
threshold <- 0
genes_to_label_plot$Direction <- ifelse(genes_to_label_plot$avg_log2FC_child > 0 & genes_to_label_plot$avg_log2FC_adult > 0, 
                                        "Up_Shared", "Down_Shared")

merged_data$Direction[merged_data$avg_log2FC_child > threshold & merged_data$avg_log2FC_adult > threshold] <- "Up_Shared"
merged_data$Direction[merged_data$avg_log2FC_child < threshold & merged_data$avg_log2FC_adult < threshold] <- "Down_Shared"
table(merged_data$Direction)
#shape
genes_to_label_plot$Shape_Group <- ifelse(
  genes_to_label_plot$X %in% c(top_5_max_pos_expr$X,top_5_min_neg_expr$X),
  "Max/Min",
  "Common"
)
#scatter plot
p_detailed <- ggplot(merged_data, aes(x = avg_log2FC_child, y = avg_log2FC_adult)) +
  
  geom_point(aes(color = Direction), alpha = 0.5, size = 1.5) +
  
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  
  # ---- Max/Min ----
geom_point(
  data = subset(genes_to_label_plot, Shape_Group == "Max/Min"),
  aes(fill = Direction),
  shape = 21,         
  color = "grey30",  
  size = 3,
  stroke = 1.2,
  alpha = 1
) +
  
  # ---- Common  ----
geom_point(
  data = subset(genes_to_label_plot, Shape_Group == "Common"),
  aes(fill = Direction),             
  shape = 23,          
  color = "grey30",   
  size = 3,
  stroke = 1.2,
  alpha = 1
) +
  geom_text_repel( data = genes_to_label_plot, 
                   aes(label = X), color = "black", 
                   size = 3.5, box.padding = 0.5, 
                   point.padding = 0.5, 
                   segment.color = 'grey50', 
                   show.legend = FALSE ) +
  
  # colors
  scale_fill_manual(values = c("Up_Shared" = "#E8544FFF", "Down_Shared" = "#7EAED3FF")) +
  scale_color_manual(values = c("Up_Shared" = "#E8544FFF", "Down_Shared" = "#7EAED3FF")) +
  labs(
    title = "up and down DEGs (Pediatric AAV vs adult AAV)",
    x = expression(paste("Pediatric AAV ", log[2], "(FC)")),
    y = expression(paste("Adult AAV ", log[2], "(FC)")),
    color = "Dir"
  ) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, color = "grey30", size = 3.5)),
    shape = guide_legend(override.aes = list(fill = "white", color = "grey30", size = 3.5))
  ) +
  theme_minimal() +
  theme(panel.border = element_rect(color = "black", fill = NA, size = 1),  
        plot.title = element_text(hjust = 0.5, face = "bold"))
print(p_detailed)
################################ORA analysis####################################
#loading packages
library(Seurat)
library(dplyr)
library(tibble)
library(clusterProfiler)
library(org.Hs.eg.db)
library(igraph)
library(enrichplot)
library(ReactomePA)
#Reactome (Glo_up common DEGs for example)
#also for Glo_down, vEC/VSMC_up, vEC/VSMC_down (common DEGs for both pediatric & adult AAV)
#also for Glo_up, Glo_down, vEC/VSMC_up, vEC/VSMC_down (specific DEGs for pediatric/adult AAV)
up_genes <- merged_data$X[merged_data$Direction == "Up_Shared"]
up_genes <- unique(na.omit(up_genes))
down_genes <- merged_data$X[merged_data$Direction == "Down_Shared"]
down_genes <- unique(na.omit(down_genes))
upregulated_genes_entrez <- bitr(up_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
downregulated_genes_entrez <- bitr(down_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
#Glo_up (common)
Glo_up_reactome <- enrichPathway(gene = upregulated_genes_entrez[,2],
                                 organism = "human",
                                 pvalueCutoff = 0.05,
                                 qvalueCutoff = 0.05,
                                 pAdjustMethod = "BH",
                                 minGSSize = 10,
                                 readable = TRUE)
Glo_up_reactome <- pairwise_termsim(Glo_up_reactome)
sim_mat <- Glo_up_reactome @termsim
redundant_terms <- which(apply(sim_mat, 1, function(x) any(x > 0.6 & x < 1)))
simplified <- Glo_up_reactome[-redundant_terms, ]
simplified <- simplified %>% filter(qvalue <= 0.05)
###########################specific pathway plots###############################
#loading packages
library(dplyr)
library(ggplot2)
library(stringr)
#loading organized pathways
#Glo for example (also for vEC/VSMC)
Glo_path_specific <- read.csv("/pathway_summary_Glo.csv")
Glo_path_specific <- Glo_path_specific %>%
  mutate(X_value = ifelse(Category == "child_specific", -log10(qvalue), log10(qvalue)),
         Description = str_trunc(Description, 50))
ggplot(Glo_path_specific , aes(x = X_value,
                               y = reorder(Description, X_value),
                               size = Count,
                               color = Direction)) +
  geom_point(alpha = 0.8) +
  scale_color_manual(values = c("Up" = "#E8544FFF", "Down" = "#7EAED3FF")) +
  scale_size_continuous(range = c(3, 8)) +
  geom_vline(xintercept = 0, color = "black", linetype = "dashed") +  
  labs(x = "-log10(q-value) (Adult <-  -> Pediatric)",
       y = "Pathway",
       color = "Direction",
       size = "Gene Count",
       title = "Top Specific Pathways in Child vs Adult") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(face = "bold"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )





