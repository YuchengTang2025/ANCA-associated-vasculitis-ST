#################################Data integration##############################
#R version 4.3.2
#loading packages
library(Seurat)
library(ggplot2)
library(dplyr)
library(tibble)
library(clustree)
library(reshape2)
library(paletteer)
library(reshape2)
########################Integrate samples#######################################
#loading data
ctrl_filtered <- readRDS("/ctrl_filtered.rds")
aav1_filtered <- readRDS("/aav1_filtered.rds")
aav2_filtered <- readRDS("/aav2_filtered.rds")
#combine three datasets
kidney.combines <- merge(x = ctrl_filtered, y = c(aav1_filtered, aav2_filtered))
names(kidney.combines@images)[2] <- "aav1"
names(kidney.combines@images)[3] <- "aav2"
#split the datasets by patient ID
kidney.list <- SplitObject(kidney.combines, split.by = "patients")
# normalize and identify variable features for each dataset independently
kidney.list <- lapply(X = kidney.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
# select features that are repeatedly variable across datasets for integration
features <- SelectIntegrationFeatures(object.list = kidney.list)
#Perform integration
kidney.anchors <- FindIntegrationAnchors(object.list = kidney.list, anchor.features = features)
#creates an 'integrated' data assay
kidney.combined <- IntegrateData(anchorset = kidney.anchors)
DefaultAssay(kidney.combined) <- "integrated"
# Run the standard workflow for visualization and clustering
kidney.combined <- ScaleData(kidney.combined, verbose = FALSE)
kidney.combined <- RunPCA(kidney.combined, verbose = FALSE)
#Elbow plot
pcs_compute=50
elbow=ElbowPlot(object = kidney.combined,ndims = pcs_compute)
elbow_point=findElbow(elbow$data$stdev) #supporting_functions
print(elbow+ geom_vline(xintercept=elbow_point,col="darkgrey"))
PCs_use_elbow=1:elbow_point
print(PCs_use_elbow)
PCs_use=PCs_use_elbow
print("PCs use UMAP")
print(PCs_use)
kidney.combined <- RunUMAP(kidney.combined, reduction = "pca", dims = 1:9) 
kidney.combined <- FindNeighbors(kidney.combined, reduction = "pca", dims = 1:9)
# Find Clusters(different resolutions)
cluster_resolutions=seq(0.2,1.2,by=0.1)
kidney.combined <- FindClusters(kidney.combined, resolution = cluster_resolutions)
Idents(kidney.combined) <- "orig.ident"
#DimPlot(kidney.combined, reduction = "umap", split.by = "orig.ident")
#DimPlot(kidney.combined, reduction = "umap", group.by = "seurat_clusters", split.by = "orig.ident")
#Choose suitable resolutions based on clustree/FindAllMarkers_top20/Celltype markers
clustree(kidney.combined, prefix="integrated_snn_res.") 
integrated_kidney <- FindClusters(kidney.combined, resolution = 0.4) 
DimPlot(integrated_kidney, reduction = "umap", group.by = "seurat_clusters", split.by = "orig.ident")
#test annotation(resolution=0.4)
levels(integrated_kidney)
meta <- integrated_kidney@meta.data
names(integrated_kidney)
meta$celltype <- meta$seurat_clusters
meta$celltype <- as.character(meta$celltype)
meta$celltype[which(meta$celltype==0)] <- "mixed tubules"
meta$celltype[which(meta$celltype==1)] <- "PT"
meta$celltype[which(meta$celltype==2)] <- "IM/Fib"
meta$celltype[which(meta$celltype==3)] <- "Glo"
meta$celltype[which(meta$celltype==4)] <- "CT/PC"
meta$celltype[which(meta$celltype==5)] <- "CT/IC"
meta$celltype[which(meta$celltype==6)] <- "TAL"
meta$celltype[which(meta$celltype==7)] <- "DCT"
meta$celltype[which(meta$celltype==8)] <- "vEC/VSMC"
meta$celltype[which(meta$celltype==9)] <- "Myo"
table(meta$celltype)
meta$celltype <- factor(meta$celltype,levels=c("PT", "TAL","DCT", "CT/PC","CT/IC", "Glo", "IM/Fib","vEC/VSMC","Myo", "mixed tubules"))
integrated_kidney@meta.data <- meta
#saveRDS(integrated_kidney, file = "/integrated_kidney.rds")
##########################nCount and nFeatures for cell types###################
Idents(integrated_kidney) <- "celltype"
levels(integrated_kidney)
cols <- c('PT' = '#006DDBFF',
          'TAL' = '#1BA3C6FF', 
          'DCT' = '#428F4DFF',
          'CT/PC' = '#98D687FF',
          'CT/IC' = '#9FDAB6FF',
          'Glo' = '#FFD700FF',
          'IM/Fib' = '#EB73B3FF',
          'vEC/VSMC'='#A26DC2FF',
          'Myo'='#E03426FF',
          'mixed tubules' = 'lightgrey') 
DimPlot(integrated_kidney, cols = cols)

VlnPlot(integrated_kidney, features = "nCount_Spatial", 
        cols = cols, pt.size = 0) +
  NoLegend()+
  #stat_compare_means(comparisons = my_comparisons, method = "wilcox.test") +
  theme(legend.position = 'none', plot.title = element_blank()) +
  ylab("nCount") +
  stat_summary(fun.y = median, geom = 'point', size = 6, color = "white", shape = 95)#+
#ylim(0, 90)
VlnPlot(integrated_kidney, features = "nFeature_Spatial", 
        cols = cols, pt.size = 0) +
  NoLegend()+
  #stat_compare_means(comparisons = my_comparisons, method = "wilcox.test") +
  theme(legend.position = 'none', plot.title = element_blank()) +
  ylab("nFeature") +
  stat_summary(fun.y = median, geom = 'point', size = 6, color = "white", shape = 95)#+
#ylim(0, 90)
VlnPlot(integrated_kidney, features = "percent.mt", 
        cols = cols, pt.size = 0) +
  NoLegend()+
  #stat_compare_means(comparisons = my_comparisons, method = "wilcox.test") +
  theme(legend.position = 'none', plot.title = element_blank()) +
  ylab("%mt") +
  stat_summary(fun.y = median, geom = 'point', size = 6, color = "white", shape = 95)#+
#ylim(0, 90)
#####################spatial plots with group labels############################ 
meta <- integrated_kidney@meta.data
meta_order <- meta[colnames(kidney.combines),]#*VIP*#after split spatial image also be split so return the metadata to raw image(celltype)
kidney.combines@meta.data <- meta_order
Idents(kidney.combines) <- "orig.ident"
levels(kidney.combines)

ctrl_sub <- subset(kidney.combines, idents = "ctrl")
ctrl_sub@images[["aav1"]]<-NULL
ctrl_sub@images[["aav2"]]<-NULL
levels(ctrl_sub)
cols <- c("ctrl"="#FFA040FF")
SpatialDimPlot(ctrl_sub, cols = cols)

aav1_sub <- subset(kidney.combines, idents = "aav1")
aav1_sub@images[["ctrl"]]<-NULL
aav1_sub@images[["aav2"]]<-NULL
levels(aav1_sub)
cols <- c("aav1"="#00C000FF")
SpatialDimPlot(aav1_sub, cols = cols)

aav2_sub <- subset(kidney.combines, idents = "aav2")
aav2_sub@images[["ctrl"]]<-NULL
aav2_sub@images[["aav1"]]<-NULL
levels(aav2_sub)
cols <- c("aav2"="#55A0FBFF")
SpatialDimPlot(aav2_sub, cols = cols)
Idents(integrated_kidney) <- "orig.ident"
cols <- c("ctrl"="#FFA040FF", "aav1"="#00C000FF", "aav2"="#55A0FBFF")
DimPlot(integrated_kidney, cols = cols)

############################cell type markers plots#############################
myMarker <- c("SLC13A1", "MIOX", "ALDOB" ,"GATM", "SLC34A1", "SLC5A2","SLC22A6", "LRP2", #PT
              "SLC12A1", "CLDN10","UMOD","ENOX1", #TAL
              "SLC12A3", #DCT
              "AQP2", "AQP3", #CT/PC
              "SLC26A7", "SLC4A1","FOXI1", "ATP6V1B1", "SLC4A9", #CT/IC
              "CFH", #parietal epithelial cells (PEC)
              "NPHS2", "PODXL","PTPRO", #podocyte 
              "KDR", #fenestrated capillary
              "EMCN", " TM4SF1", #vascular endothelium
              "MYH11", "VSTM4", #smooth muscle cell
              "PDGFRB", "ACTA2", #mesenchymal cell
              "COL8A1", #fibroblast
              "IGHG1", "CD74", "MS4A1B", #cell/plasma cell
              "CD3D", #T cell
              "CD14", #classical monocyte
              "CD68", #CD163macrophage
              "PTPRC") #Pan immune marker
Idents(integrated_kidney) <- "celltype"
Idents(integrated_kidney) <- factor(Idents(integrated_kidney),
                                levels=c("PT", "TAL", "DCT", "CT/PC", "CT/IC", "Glo", "IM/Fib","vEC/VSMC", "Myo", "mixed tubules"))
DotPlot(object = integrated_kidney, features = Features) + 
  scale_colour_gradient2(low = "#285291FF", mid = "white", high = "#91181EFF")+
  RotatedAxis() + 
  coord_flip() +
  theme (axis.title.x = element_blank (), axis.title.y = element_blank ())
###########################cell type proportion#################################
KIDNEY <-  integrated_kidney
Idents(KIDNEY) <- "celltype"
table1_1 <- as.data.frame(table(Idents(KIDNEY), KIDNEY$orig.ident))
table1_1 <- dcast(table1_1, Var1~Var2)
table1_2 <- as.data.frame(table(Idents(KIDNEY), KIDNEY$patients))
table1_2 <- dcast(table1_2, Var1~Var2)
table1 <- cbind(table1_1, table1_2)[,-5]
#cell type proportions (by groups)
Cellratio <- prop.table(table(Idents(KIDNEY), KIDNEY$orig.ident), margin = 2)
Cellratio <- as.data.frame(Cellratio)
Cellratio$Var1 <- factor(Cellratio$Var1, levels = c("PT", "TAL", "DCT","CT/PC", "CT/IC", "Glo",
                                                    "IM/Fib","vEC/VSMC", "Myo", "mixed tubules"))
Cellratio$Var2 <- factor(Cellratio$Var2, levels = c("aav2", "aav1","ctrl"))
ggplot(Cellratio) +
  geom_bar(aes(x=Var2, y=Freq, fill=Var1), stat = "identity", width = 0.7, size=0.5, color='#222222')+
  theme_classic()+
  labs(x='batches', y='Proportion of cell types')+
  coord_flip()+
  scale_fill_manual("clusters",values=c('#006DDBFF','#1BA3C6FF', '#428F4DFF',
                                        '#98D687FF','#9FDAB6FF','#FFD700FF','#EB73B3FF',
                                        '#A26DC2FF','#E03426FF', 'lightgrey'))+
  theme(panel.border = element_rect(fill = NA, colour = 'black', size = 0.5, linetype = 'solid'))
#cell type proportions (by patients)
Cellratio <- prop.table(table(Idents(KIDNEY), KIDNEY$patients), margin = 2)
Cellratio <- as.data.frame(Cellratio)
Cellratio$Var1 <- factor(Cellratio$Var1, levels = c("PT", "TAL", "DCT","CT/PC", "CT/IC", "Glo",
                                                    "IM/Fib","vEC/VSMC", "Myo", "mixed tubules"))
Cellratio$Var2 <- factor(Cellratio$Var2, levels = c("anca5", "anca4","anca3", "anca2", "anca1",
                                                    "ctrl4", "ctrl3", "ctrl2", "ctrl1"))
ggplot(Cellratio) +
  geom_bar(aes(x=Var2, y=Freq, fill=Var1), stat = "identity", width = 0.7, size=0.5, color='#222222')+
  theme_classic()+
  labs(x='batches', y='Proportion of cell types')+
  coord_flip()+
  scale_fill_manual("clusters",values=c('#006DDBFF','#1BA3C6FF', '#428F4DFF',
                                        '#98D687FF','#9FDAB6FF','#FFD700FF','#EB73B3FF',
                                        '#A26DC2FF','#E03426FF', 'lightgrey'))+
  theme(panel.border = element_rect(fill = NA, colour = 'black', size = 0.5, linetype = 'solid'))
################################T-test between groups###########################
#loading packages
library(Seurat)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(rstatix)
#loading datasets
integrated_kidney <- readRDS("/integrated_kidney.rds")
cell_proportions <- prop.table(table(integrated_kidney$celltype, integrated_kidney$sampleID), margin = 2)
cell_proportions_df <- as.data.frame(cell_proportions)
colnames(cell_proportions_df) <- c("CellType", "Sample", "Proportion")
#add group info
df <- cell_proportions_df %>%
  mutate(Group = case_when(
    grepl("ctrl", Sample) ~ "ctrl",  
    TRUE ~ Sample  
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca11", Group) ~ "mild",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca12", Group) ~ "mild",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca13", Group) ~ "mild",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca21", Group) ~ "mild",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca22", Group) ~ "mild",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca23", Group) ~ "mild",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca24", Group) ~ "mild",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca31", Group) ~ "severe",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca32", Group) ~ "severe",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca41", Group) ~ "severe",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca42", Group) ~ "severe",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca51", Group) ~ "severe",  
    TRUE ~ Group 
  ))
df <- df %>%
  mutate(Group = case_when(
    grepl("anca52", Group) ~ "severe",  
    TRUE ~ Group 
  ))
library(broom)
colnames(df) <- c("celltype", "patient", "celltype_proportion", "group")
#t-test and calculate p.value
calculate_pairwise_pvalues <- function(data) {
  groups <- unique(data$group)
  results <- list()
  for (i in 1:(length(groups) - 1)) {
    for (j in (i + 1):length(groups)) {
      group1 <- groups[i]
      group2 <- groups[j]
      subset <- data %>% filter(group %in% c(group1, group2))
      test_result <- t.test(celltype_proportion ~ group, data = subset)
      results[[paste(group1, group2, sep = "_vs_")]] <- test_result$p.value
    }
  }
  results_df <- data.frame(
    comparison = names(results),
    p.value = unlist(results)
  )
  return(results_df)
}
results <- df %>%
  group_by(celltype) %>%
  do(calculate_pairwise_pvalues(.)) %>%
  ungroup()
print(results)
#Do t-test p.value heatmap
library(ggplot2)
library(pheatmap)
library(tidyr)
heatmap_data <- as.matrix(results_wide[, -1])
rownames(heatmap_data) <- results_wide$celltype
new_order <- c("mild_vs_ctrl", "severe_vs_ctrl", "mild_vs_severe")
heatmap_data <- heatmap_data[, new_order]
pheatmap(
  heatmap_data,
  cluster_rows = FALSE,    
  cluster_cols = FALSE,   
  main = "p-value Heatmap", 
  legend_breaks = seq(0, 3.5, by = 0.5),  
  border_color = "#626E78FF",
  color = colorRampPalette(c( "white","#5F90BBFF"))(100)
)
#############################celltype per patient###############################
patient_proportions <- prop.table(table(KIDNEY$patients, KIDNEY$celltype), margin = 2)
patient_proportions <- as.data.frame(patient_proportions)
patient_proportions$Var1 <- factor(patient_proportions$Var1, levels = rev(c('ctrl1', 'ctrl2', 'ctrl3', 'ctrl4',
                                                                            'anca1', 'anca2', 'anca3', 'anca4', 'anca5')))
patient_proportions$Var2 <- factor(patient_proportions$Var2, levels = rev(c("PT", "TAL", "DCT","CT/PC", "CT/IC", "Glo",
                                                                            "IM/Fib","vEC/VSMC", "Myo", "mixed tubules")))
ggplot(patient_proportions) +
  geom_bar(aes(x=Var2, y=Freq, fill=Var1), stat = "identity", width = 0.7, size=0.5, color='#222222')+
  theme_classic()+
  labs(x='cell types', y='Ratio of cell patients')+
  coord_flip()+
  scale_fill_manual("clusters",values=c("ctrl1"="#FFC685FF",
                                        "ctrl2"="#F7AE54FF",
                                        "ctrl3"="#F49234FF",
                                        "ctrl4"="#DB5E20FF",
                                        "anca1"="#B3E0A6FF",
                                        "anca2"="#75BC69FF",
                                        "anca3"="#B9DDF1FF",
                                        "anca4"="#89B8DAFF",
                                        "anca5"="#5485B2FF"))+
  theme(panel.border = element_rect(fill = NA, colour = 'black', size = 0.5, linetype = 'solid'))



