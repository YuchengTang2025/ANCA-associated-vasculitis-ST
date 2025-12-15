##################AAV-responsive region identification##########################
#############################AAV injury markers#################################
injury_marker <- c("COL1A1", "COL1A2", "COL3A1",
                   "JCHAIN", "IGHA1", "IGHG1", "IGHG4",
                   "C1QA", "C1QB", "C1QC", "C1R", "C1S",
                   "CST3", "IGFBP6")
integrated_kidney$label <-paste0(integrated_kidney$patients,"_",integrated_kidney$celltype) 
table(integrated_kidney$label)
Idents(integrated_kidney) <- "label"
levels(integrated_kidney)
DotPlot(object = integrated_kidney, features = injury_marker) + 
  scale_colour_gradient2(low = "#285291FF", mid = "white", high = "#91181EFF")+
  RotatedAxis() + 
  coord_flip() +
  theme (axis.title.x = element_blank (), axis.title.y = element_blank ())

#########calculate clinic information vs. cell type proportions#################
#combined other cell types without Glo;Myo;IM/Fib and vEC/VSMC
integrated_kidney$injury_region <- "non-injured region"
integrated_kidney$injury_region[which(integrated_kidney$celltype=="Glo")] <- "Glo"
integrated_kidney$injury_region[which(integrated_kidney$celltype=="Myo")] <- "Myo"
integrated_kidney$injury_region[which(integrated_kidney$celltype=="IM/Fib")] <- "IM/Fib"
integrated_kidney$injury_region[which(integrated_kidney$celltype=="vEC/VSMC")] <- "vEC/VSMC"
KIDNEY <- integrated_kidney
Idents(KIDNEY) <- "celltype"
#calculate cell type proportion
Cellratio <- prop.table(table(Idents(KIDNEY), KIDNEY$patients), margin = 2)
Cellratio <- as.data.frame(Cellratio)
library(reshape2)
Cellratio_d <- dcast(Cellratio, Var1~Var2)
rownames(Cellratio_d) <- Cellratio_d$Var1
Cellratio_d <- Cellratio_d[,-1]
Cellratio_d<- t(Cellratio_d)
clinical_info <- read.csv("/AAV_info.csv", row.names = "X")
df <- cbind(clinical_info, Cellratio_d)
df <- df[-c(6:9),]
library(tidyverse)
# Function to get correletions and p.values in a "long" data frame
corr.data = function(data) {
  
  # Get correlations
  cor.vals = cor(data)
  
  # Get p-values
  cor.p = cor.mtest(data, conf.level = 0.95)$p
  rownames(cor.p) = rownames(cor.vals)
  colnames(cor.p) = colnames(cor.vals)
  
  cbind(rowvars=rownames(cor.vals), data.frame(cor.vals)) %>% 
    gather(colvars, corr, -rowvars) %>% 
    left_join(cbind(rowvars=rownames(cor.p), data.frame(cor.p)) %>% 
                gather(colvars, p.value, -rowvars))
}
df_cor <- corr.data(df)
#cor
df_f <- df_cor[,1:3]
#p.value
df_f2 <- df_cor[,c(1,2,4)]
df_wide <- df_f %>%
  pivot_wider(names_from = rowvars, values_from = corr)
df_wide2 <- df_f2 %>%
  pivot_wider(names_from = rowvars, values_from = p.value)
df_wide_f <- df_wide[7:16, 1:7]
df_wide_f2 <- df_wide2[7:16, 1:7]
df_wide_f <- as.data.frame(df_wide_f)
df_wide_f2 <- as.data.frame(df_wide_f2)
rownames(df_wide_f) <- df_wide_f$colvars
rownames(df_wide_f)
rownames(df_wide_f2) <- df_wide_f2$colvars
rownames(df_wide_f2)
row_order <- c("PT","TAL", "DCT", "CT.PC", "CT.IC",
               "Glo", "IM.Fib", "vEC.VSMC", "Myo", "mixed.tubules") 
df_wide_f <- df_wide_f[match(row_order, row.names(df_wide_f)), ]       
df_wide_f2 <- df_wide_f2[match(row_order, row.names(df_wide_f2)), ]   
col_order <- c("global.sclerotic.glomeruli", "focal.sclerotic.glomeruli","crescent.glomeruli", "injured.glmeruli","normal.glomeruli", "fibrosis")
df_wide_f <- df_wide_f[,-1]
df_wide_f2 <- df_wide_f2[,-1]
df_wide_f <- df_wide_f[,match(col_order, colnames(df_wide_f))]    
df_wide_f2 <- df_wide_f2[,match(col_order, colnames(df_wide_f2))]   
df_wide_f <- df_wide_f[,-5] #remove normal Glo
df_wide_f2 <- df_wide_f2[,-5]
# create a data frame for column annotation
df_wide_f <- t(df_wide_f)
celltype <- data.frame(celltype = colnames(df_wide_f))
row.names(celltype) <- colnames(df_wide_f)
annoCol<-list(celltype=(c('PT' = '#006DDBFF',
                          'TAL' = '#1BA3C6FF', 
                          'DCT' = '#428F4DFF',
                          'CT.PC' = '#98D687FF',
                          'CT.IC' = '#9FDAB6FF',
                          'Glo' = '#FFD700FF',
                          'IM.Fib' = '#EB73B3FF',
                          'vEC.VSMC'='#A26DC2FF',
                          'Myo'='#E03426FF',
                          'mixed.tubules' = 'lightgrey')))
library(pheatmap)
p <- pheatmap(df_wide_f, 
              annotation_col = celltype, 
              annotation_colors = annoCol, 
              #gaps_row = 9, 
              #scale='column',
              cluster_rows=TRUE, 
              cluster_cols=TRUE, 
              show_colnames = F,
              color = colorRampPalette(c("#2B5C8AFF", "white", "#C68FB5FF"))(50))
########################define AAV-responsive regions############################
#IM/Fib, Myo, Glo, vEC/VSMC defined as AAV-responsive regions in AAV tissues
table(integrated_kidney$label1)
integrated_kidney$AAV_responsive_region <- "others"
integrated_kidney$AAV_responsive_region[which(integrated_kidney$celltype=="Glo")] <- "AAV responsive region"
integrated_kidney$AAV_responsive_region[which(integrated_kidney$celltype=="IM/Fib")] <- "AAV responsive region"
integrated_kidney$AAV_responsive_region[which(integrated_kidney$celltype=="Myo")] <- "AAV responsive region"
integrated_kidney$AAV_responsive_region[which(integrated_kidney$celltype=="vEC/VSMC")] <- "AAV responsive region"
table(integrated_kidney$AAV_responsive_region)
Idents(integrated_kidney) <- "AAV responsive region"
cols <- c('AAV responsive region' = '#FC4E07',
          'others' = 'lightgrey') 
SpatialDimPlot(integrated_kidney, cols = cols)


integrated_kidney$AAV_responsive_region2 <- "others"
integrated_kidney$AAV_responsive_region2[which(integrated_kidney$celltype=="Glo")] <- "Glo"
integrated_kidney$AAV_responsive_region2[which(integrated_kidney$celltype=="Myo")] <- "Myo"
integrated_kidney$AAV_responsive_region2[which(integrated_kidney$celltype=="IM/Fib")] <- "IM/Fib"
integrated_kidney$AAV_responsive_region2[which(integrated_kidney$celltype=="vEC/VSMC")] <- "vEC/VSMC"
table(integrated_kidney$AAV_responsive_region2)
Idents(integrated_kidney) <- "AAV_responsive_region2"
levels(integrated_kidney)
cols <- c('Glo' = '#FFD700FF',
          'IM/Fib' = '#EB73B3FF',
          'Myo'='#E03426FF',
          'vEC/VSMC'='#A26DC2FF',
          'others' = 'lightgrey') 
SpatialDimPlot(integrated_kidney, cols=cols)
##################AAV-responsive region in each patient########################
Glo_p <- read.csv("/Glo_prop.csv")
IM_p <- read.csv("/IM_prop.csv")
Myo_p <- read.csv("/Myo_prop.csv")
vEC_p <- read.csv("/vEC_prop.csv")
library(ggplot2)
library(ggpubr)
library(dplyr)
patient_colors <- c("anca11" = "#64AC59FF", "anca12" = "#64AC59FF", "anca13" = "#64AC59FF", 
                    "anca21" = "#24693DFF", "anca22" = "#24693DFF", "anca23" = "#24693DFF",
                    "anca24" = "#24693DFF", "anca31" = "#90BEDEFF", "anca32" = "#90BEDEFF",
                    "anca41" = "#5081AEFF", "anca42" = "#5081AEFF", "anca51" = "#2A5783FF",
                    "anca52" = "#2A5783FF", "ctrl11" = "#F5A443FF", "ctrl12" = "#F5A443FF",
                    "ctrl21" = "darkorange", "ctrl22" = "darkorange", "ctrl31" = "#D55B21FF",
                    "ctrl32" = "#D55B21FF", "ctrl41" = "#B04723FF", "ctrl42" = "#B04723FF")
p <- ggplot(vEC_p, aes(x = group, y = celltype_proportion, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +  
  geom_jitter(aes(color = patient), width = 0.4, size = 3,) +  
  scale_fill_manual(values = c("mild" = "#B2B5B6FF", "severe" = "#808A90FF", "ctrl" = "#D5D5D5FF")) +
  scale_color_manual(values = patient_colors) +  
  labs(title = "vEC/VSMC",
       y = "Cell Type Proportion") +
  ylim(0, 0.1) +
  theme_classic() +
  theme(legend.position = "right")
p
p + stat_compare_means(
  comparisons = list(
    c("mild", "severe"),
    c("mild", "ctrl"),
    c("severe", "ctrl")
  ),
  method = "t.test", 
  label = "p.format"  
)
########################spatial feature plots for DEGs##########################
#clinical selected spatials
myMarker <- c("PLA2R1", "VEGFA",  #Glo
              "C1S", "C1R", "LUM",  "ADH1B",  #IM
              "SPARCL1", "TAGLN", #vEC
              "C3", "NNMT") #Myo
#aav1
pdf("/aav1.pdf")
levels(aav1)
for( i in 1:length(myMarker)){ 
  p1<-SpatialFeaturePlot(aav1, features = myMarker[i], slot = "scale.data") +
    scale_fill_gradient2(low = "#EAECEE", mid ="#FDEDEC", high = "darkred", limits=c(0, 1))
  print(p1)}
dev.off()

#aav2
levels(aav2)
pdf("/aav2.pdf")
for( i in 1:length(myMarker)){ 
  p1<-SpatialFeaturePlot(aav2, features = myMarker[i], slot = "scale.data", min.cutoff = 'q30') +
    scale_fill_gradient2(low = "#EAECEE", mid ="#FDEDEC", high = "darkred", limits=c(0, 1))
  print(p1)}
dev.off()

#ctrl
pdf("/ctrl.pdf")
for( i in 1:length(myMarker)){ 
  p1<-SpatialFeaturePlot(ctrl, features = myMarker[i], slot = "scale.data") +
    scale_fill_gradient2(low = "#EAECEE", mid ="#FDEDEC", high = "darkred", limits=c(0, 1))
  print(p1)}
dev.off()
#################vlnPlot for gene expression by group###########################
#DEGs in IM/Fib, Myo, Glo, vEC/VSMC
#split AAV-responsive regions
Idents(integrated_kidney) <- "celltype"
IM_sub <- subset(integrated_kidney, idents = "IM/Fib")
Idents(IM_sub) <- "orig.ident"
Glo_sub <- subset(integrated_kidney, idents = "Glo")
Idents(Glo_sub) <- "orig.ident"
vEC_sub <- subset(integrated_kidney, idents = "vEC/VSMC")
Idents(vEC_sub) <- "orig.ident"
Myo_sub <- subset(integrated_kidney, idents = "Myo")
Idents(Myo_sub) <- "orig.ident"
my_comparisons <- list(c("ctrl", "aav1"), c("ctrl", "aav2") , c("aav1", "aav2"))
cols <- c("ctrl"="#FFA040FF", "aav1"="#00C000FF", 
          "aav2"="#55A0FBFF")
#GENE = "PLA2R1", "VEGFA",  "C1S", "C1R", "LUM",  "ADH1B",  "SPARCL1", "TAGLN", "C3", "NNMT"
VlnPlot(Myo_sub, features = GENE, pt.size = 0, cols = cols) +
  geom_boxplot(width=0.1, fill="white")+
  NoLegend()+
  stat_compare_means(comparisons = my_comparisons, method = "t.test") +
  labs(y="gene expression", x = element_blank(), title = GENE)+
  ylim(-0.1, 4)
################gene expression vs. clinical info by AAV patients###############
#IM
genes <- c("C1S", "C1R", "LUM",  "ADH1B")
expr_IM <- data.frame(t(data.frame(AverageExpression(IM_aav,features = genes,assays = "Spatial",group.by = "patients"))))
clinical_info_f <- clinical_info[-c(6:9),]
df <- cbind(clinical_info_f, expr_IM)
#Glo
genes <- c("PLA2R1", "VEGFA")
expr_Glo <- data.frame(t(data.frame(AverageExpression(Glo_aav,features = genes,assays = "Spatial",group.by = "patients"))))
#clinical_info_f <- clinical_info[-c(6:9),]
df <- cbind(clinical_info_f, expr_Glo)
#vEC
genes <- c("SPARCL1", "TAGLN")
expr_vEC <- data.frame(t(data.frame(AverageExpression(vEC_aav,features = genes,assays = "Spatial",group.by = "patients"))))
#clinical_info_f <- clinical_info[-c(6:9),]
df <- cbind(clinical_info_f, expr_vEC)
#Myo
genes <- c("C3", "NNMT")
expr_Myo <- data.frame(t(data.frame(AverageExpression(Myo_aav,features = genes,assays = "Spatial",group.by = "patients"))))
#clinical_info_f <- clinical_info[-c(6:9),]
df <- cbind(clinical_info_f, expr_Myo) #/Desktop/draft_all/Tables/clinical_info/AAV_info.csv
df$group <- c("mild", "mild","severe", "severe", "severe")
#genes<- c(INFO,GENE)
p1=ggplot(df,genes=genes,aes(x= INFO, y = GENE)) +
  geom_smooth(method="lm", color="#A8450CFF") +
  geom_point(aes(color=group),size = 4) +
  theme_bw()+
  theme(panel.grid = element_blank())+
  scale_color_manual(values=c("grey50","grey20"))
p2=ggplot(df,genes=genes,aes(x= INFO, y = GENE))+
  geom_point(aes(color=group),size = 4) +
  geom_smooth(method = 'lm', color="#A8450CFF")+ 
  ggpubr::stat_cor(data=df, method = "pearson", label.y = 1)+
  theme_bw()+
  theme(panel.grid = element_blank())+
  scale_color_manual(values = c("grey50","grey20"))
plot_grid(p1,p2,ncol = 2)














