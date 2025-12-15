####################AAV responsive region specific DEGs########################
#loading packages
library(Seurat)
library(tidyverse)
library(ggplot2)
library(igraph)
library(MAST)
#loading datasets
integrated_kidney <- readRDS("/integrated_kidney.rds")
#compare DEGs between aav2-aav1, aav2-ctrl
#split IM/Fib, Glo, Myo, vEC/VSMC, PT, TAL, DCT, CT/PC, CT/IC, mixed tubules
#e.g.
#IM/Fib
IM_sub <- subset(kidney.merged, idents="IM/Fib")
Idents(IM_sub) <- "orig.ident"
aav2_aav1_IM<- FindMarkers(IM_sub, ident.1 = "aav2", ident.2 = "aav1", 
                           test.use = "MAST") #or ident.1 = "aav2", ident.2 = "ctrl"
#threshold
aav2_IM_up <- aav2_aav1_IM %>% filter(p_val_adj <= 0.05, avg_log2FC >= 0.25)
aav2_IM_down <- aav2_aav1_IM %>% filter(p_val_adj <= 0.05, avg_log2FC <= -0.25)
#remove ribosomal genes
aav2_IM_up_f <- aav_IM_up %>% filter(X != "RPLP1"& X != "RPLP2"& X != "RPLP0")
aav2_IM_down_f <- aav_IM_down %>% filter(X != "RPLP1"& X != "RPLP2"& X != "RPLP0")
##############################DEGs pathways#####################################
library(clusterProfiler)
library(org.Hs.eg.db)
library(igraph)
library(enrichplot)
library(ReactomePA)
#Reactome pathways by GSEA
#combined up and down DEGs
#split IM/Fib, Glo, Myo, vEC/VSMC, PT, TAL, DCT, CT/PC, CT/IC, mixed tubules
#e.g.
#IM/Fib
#aav2
aav2_IM_up_f <- read.csv("/aav2_IM_up_f.csv")
aav2_IM_down_f<- read.csv( "/aav2_IM_down_f.csv")
aav2_IM_up_f <- aav2_IM_up_f[,-c(1)]
aav2_IM_down_f <- aav2_IM_down_f[,-c(1)]
aav2_IM_all <- rbind(aav2_IM_up_f, aav2_IM_down_f)
symbol <- bitr(aav2_IM_all$X, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
colnames(symbol)[1]="X"
aav2_IM_all <- merge(aav2_IM_all, symbol,by="X",all=T)
aav2_IM_all <- aav2_IM_all[order(-aav2_IM_all$avg_log2FC),]
geneList <- aav2_IM_all$avg_log2FC
names(geneList) = as.character(aav2_IM_all$ENTREZID)
#geneList = sort(geneList, decreasing = TRUE)
aav2_IM_all_GSEA <- gsePathway(geneList, 
                               organism = "human",
                               pvalueCutoff = 0.2,
                               pAdjustMethod = "BH", 
                               minGSSize     = 10,
                               verbose = FALSE)
aav2_IM_all_GSEA@result$gene=rep(1)
for (i in seq(from=1,to=dim(aav2_IM_all_GSEA@result)[1])){
  a=bitr(strsplit(aav2_IM_all_GSEA@result$core_enrichment[i],'/')[[1]], fromType = "ENTREZID",toType = c( "SYMBOL"),OrgDb = org.Hs.eg.db)
  m=a$SYMBOL
  n=paste(m[1],m[2],sep = "/")
  for (j in seq(from=3,to=length(m))){
    n=paste(n,m[j],sep = "/")
  }
  aav2_IM_all_GSEA@result[i,12]=n
}
aav2_IM_all_GSEA_results <- aav2_IM_all_GSEA@result
##########################Circular plots #######################################
library(circlize) #IM/Fib, Myo, vEC/VSMC, Glo
#selected top DEGs and their pathways
#e.g. 
#IM/Fib
IM_DEGs <- read.csv("/IM_DEGs_path.csv") #pathways and genes names
unique_IM <- unique(IM_DEGs$Complement.cascade)
unique_IM <- as.data.frame(unique_IM)
IM_pathways <- read.csv("/IM_pathways.csv", row.names = "X") #genes as rows, pathways as columns, 0/1 matrix
IM_pathways_mtx <- as.matrix(IM_pathways)
colnames(IM_pathways_mtx) <- c("Complement cascade",                                  
                               "Cytokine Signaling in Immune system",                 
                               "Interferon Signaling",                                
                               "Phosphorylation of CD3 and TCR zeta chains",          
                               "Neutrophil degranulation",                            
                               "ECM proteoglycans",                                   
                               "Degradation of the extracellular matrix",             
                               "Collagen formation",                                  
                               "Binding and Uptake of Ligands by Scavenger Receptors",
                               "Keratinization",                                      
                               "SLC mediated transmembrane transport"   
)
#higher-level Reactome pathway categories
vector <- c("immune system", "immune system", "immune system", "immune system", "immune system", 
            "ECM organization", "ECM organization", "ECM organization", 
            "vesicle mediated transport",
            "developmental biology",
            "transport of small molecules"
)
vector2 <- c(vector, rep("IM_DEGs", 60))
names <- c(colnames(IM_pathways_mtx), rownames(IM_pathways_mtx))
group = structure(vector2, names = names)
color_set <- read.csv("/IM_names.csv") #gene names #color
grid.col <- structure(color_set$color, names=color_set$names)
chordDiagram(t(IM_pathways_mtx), grid.col = grid.col, 
             annotationTrack = c("grid"),
             annotationTrackHeight = 0.02)
circos.track(track.index = 1, panel.fun = function(x, y) {
  circos.text(CELL_META$xcenter, CELL_META$ylim[1], CELL_META$sector.index, 
              facing = "clockwise", niceFacing = TRUE,adj = c(0, 0.5))
}, bg.border = NA) # here set bg.border to NA is important

#Glo
Glo_DEGs <- read.csv("/Glo_DEGs_path.csv")
unique_Glo <- unique(Glo_DEGs$Binding.and.Uptake.of.Ligands.by.Scavenger.Receptors)
unique_Glo <- as.data.frame(unique_Glo)
#Top60
Glo_pathways <- read.csv("/Glo_pathways.csv", row.names = "X")
Glo_pathways_mtx <- as.matrix(Glo_pathways)
colnames(Glo_pathways_mtx) <- c("Binding and Uptake of Ligands by Scavenger Receptors",                                                                       
                                "Degradation of the extracellular matrix",                                                                                    
                                "Collagen degradation",                                                                                                       
                                "ECM proteoglycans",                                                                                                          
                                "Complement cascade",                                                                                                         
                                "Cytokine Signaling in Immune system",                                                                                        
                                "Signaling by Interleukins",                                                                                                  
                                "Regulation of  IGF transport and uptake by IGFBPs",
                                "MET promotes cell motility",                                                                                                 
                                "Detoxification of Reactive Oxygen Species",                                                                                  
                                "SLC transporter disorders",                                                                                                  
                                "Keratinization"              
)
vector <- c("vesicle-mediated transport", 
            "ECM organization", "ECM organization", "ECM organization",
            "immune system", "immune system","immune system",
            "metabolism of proteins", 
            "signal transduction",
            "cellular responses to stress",
            "disorders of transmembrane transporters",
            "developmental Biology")
vector2 <- c(vector, rep("Glo_DEGs", 55))
names <- c(colnames(Glo_pathways_mtx), rownames(Glo_pathways_mtx))
group = structure(vector2, names = names)
group
color_set <- read.csv("/Glo_names.csv")
grid.col <- structure(color_set$color, names=color_set$names)
chordDiagram(t(Glo_pathways_mtx), grid.col = grid.col, 
             annotationTrack = c("grid"),
             annotationTrackHeight = 0.02)
circos.track(track.index = 1, panel.fun = function(x, y) {
  circos.text(CELL_META$xcenter, CELL_META$ylim[1], CELL_META$sector.index, 
              facing = "clockwise", niceFacing = TRUE,adj = c(0, 0.5))
}, bg.border = NA) 

#Myo
Myo_DEGs <- read.csv("/Myo_DEGs_path.csv")
unique_Myo <- unique(Myo_DEGs$ECM.proteoglycans)
unique_Myo <- as.data.frame(unique_Myo)
Myo_pathways <- read.csv("/Myo_pathways.csv", row.names = "X")
Myo_pathways_mtx <- as.matrix(Myo_pathways)
colnames(Myo_pathways_mtx) <- c("ECM proteoglycans", 
                                "Interferon Signaling",
                                "Cytokine Signaling in Immune system",
                                "Generic Transcription Pathway"
)
vector <- c("ECM organization", 
            "immune system", "immune system",  
            "gene expression")
vector2 <- c(vector, rep("Myo_DEGs", 26))
names <- c(colnames(Myo_pathways_mtx), rownames(Myo_pathways_mtx))
group = structure(vector2, names = names)
group
color_set <- read.csv("/Myo_names.csv")
grid.col <- structure(color_set$color, names=color_set$names)
chordDiagram(t(Myo_pathways_mtx), grid.col = grid.col, 
             annotationTrack = c("grid"),
             annotationTrackHeight = 0.02)
circos.track(track.index = 1, panel.fun = function(x, y) {
  circos.text(CELL_META$xcenter, CELL_META$ylim[1], CELL_META$sector.index, 
              facing = "clockwise", niceFacing = TRUE,adj = c(0, 0.5))
}, bg.border = NA) 

#vEC/VSMC
vEC_DEGs <- read.csv("/vEC_DEGs_path.csv")
unique_vEC <- unique(vEC_DEGs$Complement.cascade)
unique_vEC <- as.data.frame(unique_vEC)
write.csv(unique_vEC, "/vEC_DEGs_unique.csv")
vEC_pathways <- read.csv("/vEC_pathways.csv", row.names = "X")
vEC_pathways_mtx <- as.matrix(vEC_pathways)
colnames(vEC_pathways_mtx) <- c("Complement cascade", 
                                "Cytokine Signaling in Immune system",                 
                                "Interferon Signaling",                                
                                "Costimulation by the CD28 family",                    
                                "Downstream TCR signaling",                            
                                "Binding and Uptake of Ligands by Scavenger Receptors",
                                "ECM proteoglycans",                                   
                                "Degradation of the extracellular matrix",             
                                "Collagen formation",                                  
                                "Regulation of IGF transport and uptake by IGFBPs",    
                                "SLC mediated transmembrane transport"      
)
vector <- c("immune system","immune system", "immune system", "immune system","immune system",
            "vesicle-mediated transport", 
            "ECM organization", "ECM organization","ECM organization",
            "metabolism of proteins",
            "disorders of transmembrane transporters"
)
vector2 <- c(vector, rep("vEC_DEGs", 47))
names <- c(colnames(vEC_pathways_mtx), rownames(vEC_pathways_mtx))
group = structure(vector2, names = names)
group
color_set <- read.csv("/vEC_names_2.csv")
grid.col <- structure(color_set$color, names=color_set$names)
chordDiagram(t(vEC_pathways_mtx), grid.col = grid.col, 
             annotationTrack = c("grid"),
             annotationTrackHeight = 0.02)
circos.track(track.index = 1, panel.fun = function(x, y) {
  circos.text(CELL_META$xcenter, CELL_META$ylim[1], CELL_META$sector.index, 
              facing = "clockwise", niceFacing = TRUE,adj = c(0, 0.5))
}, bg.border = NA)
##########################DEGs vs. clinical info################################
#IM/Fib, Myo, Glo, vec/VSMC separately
#IM/Fib as an example
#loading DEGs from aav2 
IM_logFC <- read.csv("/aav2_IM_up_f.csv")
IM_logFC_down <- read.csv("/aav2_IM_down_f.csv")
IM_logFC <- IM_logFC %>% filter(p_val_adj <= 0.05, avg_log2FC >= 0.5)
IM_logFC_down <- IM_logFC_down %>% filter(p_val_adj <= 0.05, avg_log2FC <= -0.5)
gene_up <- IM_logFC$X
gene_down <- IM_logFC_down$X
gene <- c(gene_up, gene_down)
expr_IM <- data.frame(t(data.frame(AverageExpression(IM_aav,features = gene,assays = "Spatial",group.by = "patients"))))
clinical_info_f <- clinical_info[-c(6:9),]
#DEGs vs. global sclerotic glomeruli
expr_IM_global <- expr_IM
expr_IM_global$global <- clinical_info_f$global.sclerotic.glomeruli
R2_IM=c()
P_IM=c()
E_IM=c()
for (j in seq(from=1,to=length(gene))){
  m=lm(expr_IM_global[,j]~expr_IM_global[,length(gene)+1],data = expr_IM_global)
  m=summary(m)
  R2_IM=append(R2_IM,m$adj.r.squared)
  P_IM=append(P_IM,m$coefficients[2,4])
  E_IM=append(E_IM,m$coefficients[2,1])
}
lm_IM=data.frame("r2"=R2_IM,"p"=P_IM,"e"=E_IM)
lm_IM$SYMBOL=gene
lm_IM_global_up=subset(lm_IM,p<0.05 & r2>0.2 & e>0)
lm_IM_global_down=subset(lm_IM,p<0.05 & r2>0.2 & e<0)
##DEGs vs. focal sclerotic glomeruli
expr_IM_focal <- expr_IM
expr_IM_focal$focal <- clinical_info_f$focal.sclerotic.glomeruli
R2_IM=c()
P_IM=c()
E_IM=c()
for (j in seq(from=1,to=length(gene))){
  m=lm(expr_IM_focal[,j]~expr_IM_focal[,length(gene)+1],data = expr_IM_focal)
  m=summary(m)
  R2_IM=append(R2_IM,m$adj.r.squared)
  P_IM=append(P_IM,m$coefficients[2,4])
  E_IM=append(E_IM,m$coefficients[2,1])
}
lm_IM=data.frame("r2"=R2_IM,"p"=P_IM,"e"=E_IM)
lm_IM$SYMBOL=gene
lm_IM_focal_up=subset(lm_IM,p<0.05 & r2>0.2 & e>0)
lm_IM_focal_down=subset(lm_IM,p<0.05 & r2>0.2 & e<0)
##DEGs vs. crescent glomeruli
expr_IM_crescent <- expr_IM
expr_IM_crescent$crescent <- clinical_info_f$crescent.glomeruli
R2_IM=c()
P_IM=c()
E_IM=c()
for (j in seq(from=1,to=length(gene))){
  m=lm(expr_IM_crescent[,j]~expr_IM_crescent[,length(gene)+1],data = expr_IM_crescent)
  m=summary(m)
  R2_IM=append(R2_IM,m$adj.r.squared)
  P_IM=append(P_IM,m$coefficients[2,4])
  E_IM=append(E_IM,m$coefficients[2,1])
}
lm_IM=data.frame("r2"=R2_IM,"p"=P_IM,"e"=E_IM)
lm_IM$SYMBOL=gene
lm_IM_crescent_up=subset(lm_IM,p<0.05 & r2>0.2 & e>0)
lm_IM_crescent_down=subset(lm_IM,p<0.05 & r2>0.2 & e<0)
##DEGs vs. injured glomeruli
expr_IM_injured <- expr_IM
expr_IM_injured$injured <- clinical_info_f$injured.glmeruli
R2_IM=c()
P_IM=c()
E_IM=c()
for (j in seq(from=1,to=length(gene))){
  m=lm(expr_IM_injured[,j]~expr_IM_injured[,length(gene)+1],data = expr_IM_injured)
  m=summary(m)
  R2_IM=append(R2_IM,m$adj.r.squared)
  P_IM=append(P_IM,m$coefficients[2,4])
  E_IM=append(E_IM,m$coefficients[2,1])
}
lm_IM=data.frame("r2"=R2_IM,"p"=P_IM,"e"=E_IM)
lm_IM$SYMBOL=gene
lm_IM_injured_up=subset(lm_IM,p<0.05 & r2>0.2 & e>0)
lm_IM_injured_down=subset(lm_IM,p<0.05 & r2>0.2 & e<0)
##DEGs vs. fibrosis
expr_IM_fibrosis <- expr_IM
expr_IM_fibrosis$fibrosis <- clinical_info_f$fibrosis
R2_IM=c()
P_IM=c()
E_IM=c()
for (j in seq(from=1,to=length(gene))){
  m=lm(expr_IM_fibrosis[,j]~expr_IM_fibrosis[,length(gene)+1],data = expr_IM_fibrosis)
  m=summary(m)
  R2_IM=append(R2_IM,m$adj.r.squared)
  P_IM=append(P_IM,m$coefficients[2,4])
  E_IM=append(E_IM,m$coefficients[2,1])
}
lm_IM=data.frame("r2"=R2_IM,"p"=P_IM,"e"=E_IM)
lm_IM$SYMBOL=gene
lm_IM_fibrosis_up=subset(lm_IM,p<0.05 & r2>0.2 & e>0)
lm_IM_fibrosis_down=subset(lm_IM,p<0.05 & r2>0.2 & e<0)
#summary all DEGs 
lm_IM_global_up$clinic <- "global_sclerotic_glomeruli"
lm_IM_global_up$FC <- "up"
lm_IM_global_down$clinic <- "global_sclerotic_glomeruli"
lm_IM_global_down$FC <- "down"
lm_IM_focal_up$clinic <- "focal_sclerotic_glomeruli"
lm_IM_focal_up$FC <- "up"
lm_IM_focal_down$clinic <- "focal_sclerotic_glomeruli"
lm_IM_focal_down$FC <- "down"
lm_IM_crescent_up$clinic <- "crescent_glomeruli"
lm_IM_crescent_up$FC <- "up"
lm_IM_crescent_down$clinic <- "crescent_glomeruli"
lm_IM_crescent_down$FC <- "down"
lm_IM_injured_up$clinic <- "injured_glomeruli"
lm_IM_injured_up$FC <- "up"
lm_IM_injured_down$clinic <- "injured_glomeruli"
lm_IM_injured_down$FC <- "down"
lm_IM_fibrosis_up$clinic <- "fibrosis"
lm_IM_fibrosis_up$FC <- "up"
lm_IM_fibrosis_down$clinic <- "fibrosis"
lm_IM_fibrosis_down$FC <- "down"
lm_IM_all <- rbind(lm_IM_global_up,lm_IM_global_down,
                   lm_IM_focal_up, lm_IM_focal_down,
                   lm_IM_crescent_up, lm_IM_crescent_down,
                   lm_IM_injured_up, lm_IM_injured_down, 
                   lm_IM_fibrosis_up, lm_IM_fibrosis_down)
#################DEGs correlated with clinical info#############################
IM_freq_table <- table(lm_IM_all$SYMBOL)
sorted_IM_freq_table <- sort(IM_freq_table, decreasing = TRUE)
print(sorted_IM_freq_table)
sorted_IM_freq_table <- as.data.frame(IM_freq_table)
DEGs_list <- c("IGHG3", "IGLC1", "IGLC2", "IGHA1", "IGKC","IGLC3", "IGHG1",
               "IGHG4", "JCHAIN", "IGHG2", "C1S", "C1R", "LUM", "C7", "CCL21", 
               "C1QA", "TMSB4X", "HLA-DPA1", "HLA-DPB1", "CCL19", "DCN", "ADH1B", "SERPINF1")
inter_IM <- intersect(sorted_IM_freq_table$Var1, DEGs_list)
#inter_IM
IM_pathways <- read.csv("/IM_pathways.csv")
inter_IM_2 <- intersect(sorted_IM_freq_table$Var1, IM_pathways$X)
inter_IM_2
#heatmap showing gene expressions for each patient
#IM as an example
genes <- inter_IM_2
expr_IM <- data.frame(t(data.frame(AverageExpression(IM_sub,features = genes,assays = "Spatial",group.by = "patients"))))
expr_IM <- as.matrix(t(expr_IM))
row_order <- c("C3","C1S", "C1R", "CFB", "PROS1",
               "MT2A", "CEBPD", "VIM", "TIMP1", "SAMHD1",
               "HLA.DPB1", "FOXO3", "PSME1", "FTH1",
               "CRISPLD2", "LUM", "COL3A1", "VCAN", "DCN",
               "COL4A1", "TNC", "FBN1", "PPIB","CD163",
               "LRP1", "SLC26A7","SLC12A3", "SLC4A1") 
expr_IM <- expr_IM[match(row_order, row.names(expr_IM)), ]       
colnames(expr_IM) <- c("aav1", "aav2", "aav3", "aav4", "aav5",
                       "ctrl1", "ctrl2", "ctrl3", "ctrl4")
colnames(expr_IM)
col_order <- c("ctrl1","ctrl2","ctrl3","ctrl4","aav1","aav2", "aav3","aav4","aav5")
expr_IM <- expr_IM[,match(col_order, colnames(expr_IM))] 
library(pheatmap)
IM <- read.csv("/IM.csv", row.names = "X")
group <- data.frame(celltype = colnames(IM))
pdf("/IM_heatmap.pdf", 5,5)
pheatmap(IM, 
         #scale='column',
         annotation_col = group, 
         annotation_colors = annoCol, 
         cluster_rows=FALSE, 
         cluster_cols=FALSE, 
         show_colnames = F,
         border_color=NA,
         color = colorRampPalette(c("#FAEEF2", "#AD1457FF"))(50))
dev.off()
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

#Myo
row_order <- c("VCAN", "SERPINE1", "TNC", "COL4A1", "SOD2",
               "MCL1", "PSMA5", "CEBPB", "DDIT4", "NPM1") 

#Glo
row_order <- c("COL3A1", "COL1A2", "FTH1", "COL8A1", "COL16A1",
               "FBN1", "C3", "VIM", "MT2A", "TNFRSF12A",
               "CRLF1", "FOXO3", "SLC12A1", "JUP", "KRT16") 
#vEC/VSMC
row_order <- c("C1R", "C3", "C1S", "SERPING1", "PROS1",
               "CEBPD", "BCL6", "JUNB", "XAF1", "LRP1",
               "FTH1", "LUM", "VCAN", "CTSS", "IGFBP7",
               "SLC12A3") 
#heatmap showing correlation between clinical info and DEGs for each patient
#IM/Fib
breaks <- seq(0.6, 1, length.out = 50) 
IM_p <- read.csv("/IM_clinical_cor.csv", row.names = "X") #organized from lm_IM_all
group <- data.frame(celltype = colnames(IM_p))
pheatmap(IM_p, 
         #scale='column',
         annotation_col = group, 
         annotation_colors = annoCol, 
         cluster_rows=FALSE, 
         cluster_cols=FALSE, 
         show_colnames = F,
         border_color=NA,
         color = colorRampPalette(c("white", "grey"))(50),
         breaks = breaks)


















