###########################NicheNet for L-R interactions#######################
#spatial cell-cell interaction
#NICHES
#https://msraredon.github.io/NICHES/articles/01%20NICHES%20Spatial.html
library(Seurat)
library(dplyr)
library(tibble)
library(NICHES)
library(ggplot2)
library(ggpubr)
library(scales)
library(stringr)
#Estimating Microenvironment from Spatial Data
#format spatial coordinates and normalize
#aav1
aav1_sub@meta.data$x <- aav1_sub@images$aav1@coordinates$row
aav1_sub@meta.data$y <- aav1_sub@images$aav1@coordinates$col
#data already normalized
#DefaultAssay(aav1_sub) <- "Spatial"
#aav1_sub <- NormalizeData(aav1_sub)
#aav2
aav2_sub@meta.data$x <- aav2_sub@images$aav2@coordinates$row
aav2_sub@meta.data$y <- aav2_sub@images$aav2@coordinates$col
#ctrl
ctrl_sub@meta.data$x <- ctrl_sub@images$ctrl@coordinates$row
ctrl_sub@meta.data$y <- ctrl_sub@images$ctrl@coordinates$col
#remove images
#ctrl
ctrl_sub@images[["aav1"]] <- NULL
ctrl_sub@images[["aav2"]] <- NULL
#aav1
aav1_sub@images[["ctrl"]] <- NULL
aav1_sub@images[["aav2"]] <- NULL
#SpatialDimPlot(aav1_sub)
#aav2
aav2_sub@images[["ctrl"]] <- NULL
aav2_sub@images[["aav1"]] <- NULL

sample_list <- list(ctrl_sub, aav1_sub, aav2_sub)
names(sample_list) <- c("ctrl", "aav1", "aav2")
#Run NICHES
#list
scc.list <- list()
#for(i in 1:length(aav_list)){
for(i in 1:length(sample_list)){
  print(i)
  #scc.list[[i]] <- RunNICHES(aav_list[[i]],
  scc.list[[i]] <- RunNICHES(sample_list[[i]],
                             LR.database="omnipath",
                             species="human",
                             assay="Spatial",
                             position.x = 'x',
                             position.y = 'y',
                             cell_types = "injury_region",
                             min.cells.per.ident=1,
                             min.cells.per.gene = 10,
                             meta.data.to.map = c('orig.ident','patients','injury_region', "celltype"),
                             SystemToCell = T,
                             CellToCell = T)
names(scc.list) <- names(sample_list)
#isolate output of interest
temp.list <- list()
for(i in 1:length(scc.list)){
  temp.list[[i]] <- scc.list[[i]]$CellToCell # Isolate CellToCell Signaling
  temp.list[[i]]$Condition <- names(scc.list)[i] # Tag with metadata
}
#merge and clean
# Merge together
scc.merge <- merge(temp.list[[1]],temp.list[2])
scc.merge <- merge(scc.merge,temp.list[3])
scc.merge <- JoinLayers(scc.merge)
scc.sub <- subset(scc.merge,nFeature_CellToCell > 10) # Requesting at least 10 distinct ligand-receptor interactions between two cells
#Visualize full dataset
# Perform initial visualization
scc.sub <- NormalizeData(scc.sub)
scc.sub <- ScaleData(scc.sub)
scc.sub <- FindVariableFeatures(scc.sub,selection.method = "disp")
scc.sub <- RunPCA(scc.sub,npcs = 50)
ElbowPlot(scc.sub,ndim=50)
scc.sub <- RunUMAP(scc.sub,dims = 1:7)
DimPlot(scc.sub,group.by = 'VectorType')+NoLegend()
DimPlot(scc.sub,group.by = 'Condition')
cols <- c("Glo"="#FFD700FF", 'IM/Fib' = '#EB73B3FF', 'Myo'='#E03426FF', 
          'vEC/VSMC' = '#A26DC2FF', 'non-injured region' = 'lightgrey')
DimPlot(scc.sub,group.by = 'ReceivingType', cols = cols)
DimPlot(scc.sub,group.by = 'SendingType', cols = cols)
meta_sub <- scc.sub@meta.data
#subset aav1 & aav2                 
scc.sub_f <- scc.sub[,meta_sub_f$X]
Idents(scc.sub_f) <- "orig.ident"               
levels(scc.sub_f)
aav1.sub <- subset(scc.sub_f, idents = "aav1")
aav2.sub <- subset(scc.sub_f, idents = "aav2")
ctrl.sub <- subset(scc.sub_f, idents = "ctrl")
# clusters
table(ctrl.sub$VectorType)
cluster.set <- unique(ctrl.sub$VectorType)
# overall nFeature
sum(rowSums(ctrl.sub[['CellToCell']]$counts) != 0)

# nFeature for each cluster
sapply(X = cluster.set, function(c) {
  cells.c <- WhichCells(object = ctrl.sub, expression = VectorType == c)
  nFeature.c <- sum(rowSums(ctrl.sub[['CellToCell']]$counts[, cells.c ]) != 0)
  return(nFeature.c)
}
)
########################differential expressed L-R pairs########################
#Focus on a single cell-cell cross of interest
unique(scc.sub@meta.data$VectorType) # as an example
VOI <- "IM/Fib—IM/Fib" 
#VOI <- "Myo—Myo"
#VOI <- "Glo—Glo"
#VOI <- "vEC/VSMC—vEC/VSMC"
sample_IM <- subset(scc.sub_f, subset = VectorType == VOI)
sample_IM <- subset(scc.sub_f, subset = VectorType == VOI)
sum(sample_IM@meta.data$Condition == "aav1")
sum(sample_IM@meta.data$Condition == "aav2")
sum(sample_IM@meta.data$Condition == "ctrl")
Idents(sample_IM) <- sample_IM@meta.data$Condition
#scale the subsetted data
sample_IM <- FindVariableFeatures(sample_IM,assay='CellToCell',selection.method = "disp")
#dispersion (disp): selects the genes with the highest dispersion values
sample_IM <- ScaleData(sample_IM, assay='CellToCell')
#find markers (here we use wilcox, but ROC and other tests can be used as well)
levels(sample_IM)
markers <- FindAllMarkers(sample_IM, test.use = "wilcox",assay='CellToCell')
markers_f <- markers %>% filter(p_val_adj <= 0.05)
markers_f$gene <- gsub("—", "-", markers_f$gene)
rownames(markers_f) <- gsub("—", "-", rownames(markers_f))
################################Plots###########################################
IM_M5_LR <- read.csv("/CXCR4_HLAF_LRpairs.csv", row.names = "X")
IM_M5_LR <- as.data.frame(t(IM_M5_LR))
rownames(IM_M5_LR)
ID <- as.data.frame(c("CD74—CXCR4","MIF—CXCR4" ,"CXCL12—CXCR4", "HMGB1—CXCR4", "CXCL14—CXCR4", "TGFB1—CXCR4", "CD4—CXCR4", "CALR—HLA-F", "B2M—HLA-F"))  
names(ID) <- "pairs"
rownames(IM_M5_LR) <- ID$pairs
IM_M5_LR <- as.data.frame(t(IM_M5_LR))
meta_IM_sending <- IM_sending_all@meta.data %>% select(Condition, label)
comb_IM_sending <- cbind(meta_IM_sending, IM_M5_LR)
library(reshape2)
IM_sending_avg <- comb_IM_sending  %>%                                       
  group_by(label) %>%                         # Specify group indicator
  summarise_all(mean)
IM_sending_avg <- IM_sending_avg[,-2] 
IM_sending_avg_f <- IM_sending_avg %>% filter("ctrl_IM/Fib—IM/Fib" == label|"aav1_IM/Fib—IM/Fib" == label |"aav2_IM/Fib—IM/Fib" == label)
IM_sending_avg_m <- melt(IM_sending_avg_f, id.vars = c("label"))
IM_sending_avg_m$label <- factor(IM_sending_avg_m$label, levels = c("ctrl_IM/Fib—IM/Fib", "aav1_IM/Fib—IM/Fib", "aav2_IM/Fib—IM/Fib"))
p <- ggplot(IM_sending_avg_m,aes(x=label,y=variable,fill=value)) 
p <- p + geom_tile(col="grey") 
p <- p + scale_fill_gradient(low="white",high = "red")  
p <- p + xlab("pairs") + ylab("label")+  theme(axis.text.x = element_text(angle = 45, hjust=1))
p

CXCR4_list <- read.csv("/LR_select/CXCR4_list.csv")
CXCR4_list$gene <- factor(CXCR4_list$gene, levels = c("CD74-CXCR4", "MIF-CXCR4", "CXCL12-CXCR4", "HMGB1-CXCR4", "CXCL14-CXCR4", "TGFB1-CXCR4", "CD4-CXCR4","CALR-HLA-F","B2M-HLA-F"))
#up
ggplot(CXCR4_list, aes(x = cluster, y = gene, size = avg_log2FC, fill = p_val_adj)) +
  geom_point(shape = 21, alpha = 0.7, stroke =1.5) +
  scale_size_continuous(range = c(3, 10)) +
  scale_fill_gradient(low = "orange", high = "#EAE4EBFF") +  # P-value color
  scale_color_manual(values = group_colors) +  # Group colors
  labs(x = "Groups", y = "Pathways") +
  #ggtitle("up-regulated Reactome pathways(IM/Fib vs non-injury)") +
  theme_light() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 16, color = group_colors),  # X-axis label colors
    axis.text.y = element_text(size = 16),
    legend.title = element_blank(),
    #legend.position = "bottom",
    #legend.justification='left',
    axis.title.x=element_blank(),
    axis.title.y=element_blank(),
    plot.title = element_text(size = 16, hjust = 0.5)
  )
#####################################enrichment#################################
#R4.3.3
#GSEA
library(clusterProfiler)
library(dplyr)
library(reshape2)
library(igraph)
library(enrichplot)
IM_aav2_list <- read.csv("/IM_aav2_list.csv")
Myo_aav2_list <- read.csv("/Myo_aav2_list.csv")
Glo_aav2_list <- read.csv("/Glo_aav2_list.csv")
#ORA for an example
eg <- bitr(IM_aav2_list$genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
enrich <- enrichGO(gene    = eg[,2],
                   OrgDb         = "org.Hs.eg.db",
                   ont           = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   minGSSize = 10,
                   readable      = TRUE)
enrich <- pairwise_termsim(enrich)
enrich@result = enrich@result %>% filter(qvalue <= 0.05) #BH <= 0.05
enrich_sim  <- clusterProfiler::simplify(enrich, cutoff=0.6, by="p.adjust", select_fun=min)
enrich_res <- enrich_sim@result
############################InterCellar#########################################
library(stringr)
#split 'player' column using '_' as the separator
markers_f[c('geneA', 'geneB')] <- str_split_fixed(markers_f$gene, '_', 2)
markers_f[c('clustA', 'clustB')] <- str_split_fixed(markers_f$cluster, '—', 2)
library(InterCellar)
InterCellar::run_app( reproducible = TRUE )