######################hdWGCNA test for aav2 ####################################
#loading packages
library(Seurat)
library(tidyverse)
library(cowplot)
library(patchwork)
library(ggrepel)
library(hdWGCNA)
library(WGCNA)
library(proxy)
enableWGCNAThreads(nThreads = 8)
theme_set(theme_cowplot())
library(ggplot2)
library(igraph)
set.seed(12345)
#loading data #/integrated_kidney.rds
#subset aav2
Idents(integrated_kidney) <- "orig.ident"
levels(integrated_kidney)
aav2_obj <- subset(integrated_kidney, idents = "aav2")
SpatialDimPlot(aav2_obj)
aav2_obj@images[["ctrl"]] <- NULL
aav2_obj@images[["aav1"]] <- NULL
image_df <- do.call(rbind, lapply(names(aav2_obj@images), function(x){
  aav2_obj@images[[x]]@coordinates
}))
new_meta <- merge(aav2_obj@meta.data, image_df, by='row.names')
# fix the row ordering to match the original seurat object
rownames(new_meta) <- new_meta$Row.names
ix <- match(as.character(colnames(aav2_obj)), as.character(rownames(new_meta)))
new_meta <- new_meta[ix,]
new_meta <- new_meta[,-1]
# add the new metadata to the seurat object
aav2_obj@meta.data <- new_meta
head(image_df)
#
aav2_obj <- SetupForWGCNA(
  aav2_obj,
  gene_select = "fraction",
  fraction = 0.05,
  wgcna_name = "aav2"
)
aav2_obj <- MetaspotsByGroups(
  aav2_obj,
  group.by = c("celltype"),
  ident.group = "celltype",
  assay = 'Spatial'
)
aav2_obj  <- NormalizeMetacells(aav2_obj)
#Co-expression network analysis
# set expression matrix for hdWGCNA
DefaultAssay(aav2_obj) <- "Spatial"
aav2_obj  <- SetDatExpr(aav2_obj)
# test different soft power thresholds
aav2_obj <- TestSoftPowers(aav2_obj)
plot_list <- PlotSoftPowers(aav2_obj)
print(wrap_plots(plot_list, ncol=2))
# construct co-expression network:
aav2_obj <- ConstructNetwork(
  aav2_obj,
  soft_power = 9,
  tom_name='test',
  overwrite_tom=TRUE
)
PlotDendrogram(aav2_obj, main='Spatial hdWGCNA dendrogram')
aav2_obj <- ModuleEigengenes(aav2_obj)
aav2_obj <- ModuleConnectivity(aav2_obj)
#reset the module names with the prefix “SM” (spatial modules).
aav2_obj <- ResetModuleNames(
  aav2_obj,
  new_name = "SM"
)
modules <- GetModules(aav2_obj) %>% subset(module != 'grey')
head(modules[,1:3])
#visualize module eigengenes using the Seurat functions DotPlot and SpatialFeaturePlot
# get module eigengenes and gene-module assignment tables
MEs <- GetMEs(aav2_obj)
modules <- GetModules(aav2_obj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']
# add the MEs to the seurat metadata so we can plot it with Seurat functions
aav2_obj@meta.data <- cbind(aav2_obj@meta.data, MEs)
# plot with Seurat's DotPlot function
Idents(aav2_obj) <- "celltype"
p <- DotPlot(aav2_obj, features=mods, group.by = 'celltype', dot.min=0.1)
# flip the x/y axes, rotate the axis labels, and change color scheme:
p <- p +
  coord_flip() +
  RotatedAxis() +
  scale_color_gradient2(high='red', mid='grey95', low='blue') +
  xlab('') + ylab('')
p
#get hub genes
hub_df <- GetHubGenes(aav2_obj, n_hubs = 10000)
###############################AddModuleScores#################################
integrated_kidney <- AddModuleScore(integrated_kidney,
                                features = list(hub_df$gene_name[hub_df$module=="SM3"]), #M2/M11/M3/M8
                                assay = "Spatial",
                                name = "SM3")
my_levels <- c("IM/Fib", "Myo", "Glo", "vEC/VSMC", "non-injured region")
integrated_kidney$injury_region <- factor(integrated_kidney$injury_region, levels = my_levels)
Idents(integrated_kidney) <- "injury_region"
cols <- c('Glo' = '#FFD700FF',
          'IM/Fib' = '#EB73B3FF',
          'Myo'='#E03426FF',
          'vEC/VSMC'='#A26DC2FF',
          'others' = 'lightgrey') 
VlnPlot(integrated_kidney, features = "SM3", cols = cols)+ #M2/M11/M3/M8
  geom_boxplot(width=0.1, fill="white")+
  NoLegend()
#################################pathways for WGCNA network#####################
aav2_M2_IM <- read.csv("/aav2_M2_IM.csv")
aav2_M11_IM <- read.csv("/aav2_M11_IM.csv")
aav2_M3_Myo <- read.csv("/aav2_M3_Myo.csv")
aav2_M8_Glo <- read.csv("/aav2_M8_Glo.csv")
#ORA
#M2
eg <- bitr(aav2_M2_IM$gene_name, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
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
#M11
eg <- bitr(aav2_M11_IM$gene_name, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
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
#M3
eg <- bitr(aav2_M3_Myo$gene_name, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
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
#M8
eg <- bitr(aav2_M8_Glo$gene_name, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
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
################################TOM for Cytoscape###############################
TOM <- GetTOM(aav2_obj, "aav2")
TOM <- as.data.frame(TOM)
selected_genes <- c(aav2_M8_Glo$gene_name) #aav2_M2_IM, aav2_M11_IM, aav2_M3_Myo
TOM_f <- TOM[selected_genes,]
TOM_f <- t(TOM_f)
TOM_f <- as.data.frame(TOM_f)
TOM_f <- TOM_f[selected_genes,]
library(GENIE3)
TOM_f <- as.matrix(TOM_f)
TOM_t <- getLinkList(TOM_f)
TOM_t <- as.data.frame(TOM_t)






















