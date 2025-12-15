#####individual quality assessment and preprocessing in STUtility and Seurat####
###############################STUtility segment################################
#loading packages
library(STutility) 
library(hdf5r)
library(dplyr)
library(Seurat)
library(magrittr)
library(imager)
library(EBImage)
#loading raw data
#aav2
infoTable <- data.frame(
  samples = "aav2/outs/filtered_feature_bc_matrix.h5",
  spotfiles = "aav2/outs/spatial/tissue_positions.csv",
  imgs = "aav2/outs/spatial/tissue_hires_image.png",
  json = "aav2/outs/spatial/scalefactors_json.json",
  stringsAsFactors = FALSE)
aav2 <- InputFromTable(infotable = infoTable,
                        platform =  "Visium", disable.subset = TRUE)
aav2 <- LoadImages(aav2, time.resolve = FALSE)
#aav1
infoTable <- data.frame(
  samples = "aav1/outs/filtered_feature_bc_matrix.h5",
  spotfiles = "aav1/outs/spatial/tissue_positions.csv",
  imgs = "aav1/outs/spatial/tissue_hires_image.png",
  json = "aav1/outs/spatial/scalefactors_json.json",
  stringsAsFactors = FALSE)
aav1 <- InputFromTable(infotable = infoTable,
                       platform =  "Visium", disable.subset = TRUE)
aav1 <- LoadImages(aav1, time.resolve = FALSE)
#control
infoTable <- data.frame(
  samples = "control/outs/filtered_feature_bc_matrix.h5",
  spotfiles = "control/outs/spatial/tissue_positions.csv",
  imgs = "control/outs/spatial/tissue_hires_image.png",
  json = "control/outs/spatial/scalefactors_json.json",
  stringsAsFactors = FALSE)
ctrl <- InputFromTable(infotable = infoTable,
                       platform =  "Visium", disable.subset = TRUE)
ctrl <- LoadImages(ctrl, time.resolve = FALSE)

#STUtility manual annotation 
#label group, patients ID, and samples ID 
ctrl <- ManualAnnotation(ctrl) #ctrl/aav1/aav2
ctrl$patients <- ctrl$labels #ctrl/aav1/aav2
ctrl$sampleID <- ctrl$labels #ctrl/aav1/aav2
# Subset by a predefined set of spots
# remove useless spots (depend on the biopsy)
#ctrl/aav1/aav2
meta_ctrl <- ctrl@meta.data
nrow(meta_ctrl)
meta_ctrl <- meta_ctrl %>% filter(orig.ident != "Default")
keep.spots <- rownames(meta_ctrl)
ctrl<- SubsetSTData(ctrl, spots = keep.spots)
#save meta from STUtility

####################Create Seurat Objects & set metadata########################
#ctrl/aav1/aav2
library(Seurat)
library(tidyverse)
library(ggplot2)
library(patchwork)
library(hdf5r)
ctrl <- Load10X_Spatial(
  data.dir = '/control/outs',  #the file contains Space Ranger outs #/aav1/outs #/aav2/outs
  assay = "Spatial",
  slice = "C1", 
  filter.matrix = TRUE, 
  to.upper = FALSE)
SpatialDimPlot(ctrl)

# add metadata
meta <- ctrl@meta.data
meta <- meta %>% rownames_to_column()
meta <- left_join(meta, meta_ctrl, by = "rowname")
meta <- meta %>% column_to_rownames()
ctrl@meta.data <- meta
# change levels
Idents(ctrl) <- "patients"
my_levels <- c("ctrl1", "ctrl2", "ctrl3", "ctrl4")
#my_levels <- c("anca1", "anca2") #for aav1
#my_levels <- c("anca3", "anca4", "anca5) # for aav2
Idents(ctrl) <- factor(Idents(ctrl), levels = my_levels)
SpatialDimPlot(ctrl)

################################add percent.mt##################################
#ctrl/aav1/aav2
ctrl[["percent.mt"]] <- PercentageFeatureSet(ctrl, pattern = "^MT-")
VlnPlot(ctrl, features = "percent.mt", pt.size = 0.5) + 
  scale_y_continuous(limits = c(0,70)) +
  NoLegend()
SpatialFeaturePlot(ctrl, features = "percent.mt") 
##############################add percent.ribo##################################
#ctrl/aav1/aav2
C <- GetAssayData(object = ctrl, slot = "counts")
rb.genes <- rownames(ctrl[grep("^RP[SL]",rownames(ctrl))])
percent.ribo <- Matrix::colSums(C[rb.genes,])/Matrix::colSums(C)*100
ctrl <- AddMetaData(ctrl, percent.ribo, col.name = "percent.ribo")
VlnPlot(ctrl, features = "percent.ribo", pt.size = 0.5) + NoLegend()
SpatialFeaturePlot(ctrl, features = "percent.ribo") 
#########################QC (lowly exp genes filtered)##########################
#ctrl/aav1/aav2
# filter genes
counts <- as.data.frame(ctrl@assays$Spatial@counts)
dim(counts)
#check unique
genename <- as.data.frame(rownames(counts))
genename <- unique(genename)
#remove zero gene in all spots
counts <- counts[rowSums(counts) > 0,] 
dim(counts)
#expression (gene counts >=1) in spots
SpotsPerGene <- as.data.frame(rowSums(counts > 0)) 
names(SpotsPerGene) <- "SpotsPerGene"
summary(SpotsPerGene) 
q = quantile(SpotsPerGene$SpotsPerGene, 0.1)
#0.1: 10% spots exp this gene
q #aav2:q=2 #aav1:q=1 #ctrl:q=1
#density plot
ggplot(SpotsPerGene, aes(x=SpotsPerGene)) + geom_histogram(binwidth = 1, fill = "lightblue") + 
  scale_x_continuous(limits = c(0,50), breaks = seq(0,10,1)) + 
  labs(x = "Gene distribution in No. of spots", y = "frequency") +
  geom_vline(xintercept = q) +
  ggtitle("ctrl: intercept = 10%")+
  theme_bw()
#cutoff: over than 1 spots express genes
counts <- counts[rowSums(counts >=1) > 1,]
dim(counts)
filtered_genes <- rownames(counts)
ctrl_filtered <- ctrl[filtered_genes,]
saveRDS(ctrl_filtered, file = "/ctrl_filtered.rds")
#saveRDS(aav1_filtered, file = "/aav1_filtered.rds")
#saveRDS(aav2_filtered, file = "/aav2_filtered.rds")




