####################RCTD deconvolution##########################################
#loading packages
library(spacexr)
library(Matrix)
library(Seurat)
library(tibble)
library(dplyr)
library(ggplot2)
library(reshape2)
library(tidyr)
#loading data
#integrated_kidney.rds
integrated_kidney <-readRDS("/integrated_kidney.rds")
# Single-Cell Reference
KCA_subset <- readRDS("/KCA_subset_20230227.rds")
levels(integrated_kidney)
SpatialDimPlot(integrated_kidney)
Idents(integrated_kidney) <- "orig.ident"
aav2 <- subset(integrated_kidney, idents = "aav2") #severe
aav2@images[["ctrl"]] <- NULL
aav2@images[["aav1"]] <- NULL 
SpatialDimPlot(aav2)
ctrl <- subset(integrated_kidney, idents = "ctrl") #control
ctrl@images[["aav2"]] <- NULL
ctrl@images[["aav1"]] <- NULL
SpatialDimPlot(ctrl)
aav1 <- subset(integrated_kidney, idents = "aav1") #mild
aav1@images[["aav2"]] <- NULL
aav1@images[["ctrl"]] <- NULL
SpatialDimPlot(aav1)

counts <- GetAssayData(KCA_subset, assay = "RNA", slot = "counts")
counts <- as.matrix(counts)
mode(counts) <- "integer" 
#load in meta_data (cell types, and nUMI)
meta_ref <- FetchData(KCA_subset, vars = c("ID", "nCount_RNA")) 
meta_ref <- rownames_to_column(meta_ref)

# create cell_types named list
cell_types <- meta_ref$ID
names(cell_types) <- meta_ref$rowname 
# convert to factor data type
cell_types <- as.factor(cell_types)

# create nUMI named list
nUMI <- meta_ref$nCount_RNA
names(nUMI) <- meta_ref$rowname 
mode(nUMI) <- "integer" 

### Create the Reference object
counts <- as(counts, "dgCMatrix")
reference <- Reference(counts, cell_types, nUMI)

#organize our datasets (aav1, aav2, ctrl)
#aav1 for example
counts <- GetAssayData(aav1, assay = "Spatial", slot = "counts")
counts <- as.matrix(counts)
coords <- aav1@images$aav1@coordinates[,c(5,4)]
coords$imagecol <- (coords$imagecol - min(coords$imagecol))/(max(coords$imagecol) - 
                                                               min(coords$imagecol))
coords$imagerow <- 1- (coords$imagerow - min(coords$imagerow))/(max(coords$imagerow) - 
                                                                  min(coords$imagerow))
nUMI <- colSums(counts) # In this case, total counts per pixel is nUMI
### Create SpatialRNA object
counts <- as(counts, "dgCMatrix")
puck <- SpatialRNA(coords, counts, nUMI)
myRCTD <- create.RCTD(puck, reference, max_cores = 4)

#run RCTD
myRCTD <- run.RCTD(myRCTD, doublet_mode = 'full') #download to run
results <- myRCTD@results
# normalize the cell type proportions to sum to 1.
norm_weights <- normalize_weights(results$weights) 
norm_weights <- as.matrix(norm_weights)
#organized the RCTD results to metadata
#aav1 for example
meta <- aav1@meta.data
meta_f <- meta %>% select(orig.ident, celltype)
meta_f <- rownames_to_column(meta_f)
norm_weights <- rownames_to_column(as.data.frame(norm_weights))
meta_f <- left_join(meta_f, norm_weights) %>% column_to_rownames()
write.csv(meta_f, file="/meta_aav1_addRCTD.csv") #meta_aav2_addRCTD.csv; meta_ctrl_addRCTD.csv

##############################waffle plots######################################
#loading packages
library(waffle)
library(patchwork)
#loading data
meta_aav1 <- read.csv("/meta_aav1_addRCTD.csv", row.names = "X")
meta_aav2 <- read.csv("/meta_aav2_addRCTD.csv", row.names = "X")
meta_ctrl <- read.csv("/meta_ctrl_addRCTD.csv", row.names = "X")
#aav1 for example
#combined all immune cells from RCTD results
immune_cols <- c("B_cell","CD4_T_cell","CD8_T_cell","classical_monocyte","dendritic_cell",
                 "macrophage","Mast_cell","Neutrophil","NK_cell","NKT_cell","non_classical_monocyte",
                 "Plasmacytoid_dendritic_cell")
immune_cols <- intersect(immune_cols, colnames(meta_aav1))
meta_aav1 <- meta_aav1 %>%
  mutate(Immune_cells = rowSums(across(all_of(immune_cols)), na.rm = TRUE))
meta_aav1 <- meta_aav1 %>%
  select(-all_of(immune_cols))
meta_aav1 <- meta_aav1[,-1]
#combined aav1, aav2, ctrl RCTD results
meta_all <- rbind(meta_ctrl, meta_aav1)
meta_all <- rbind(meta_all, meta_aav2)

#calculated cell type proportions from integrated RCTD results
df_summary <- meta_all %>%
  group_by(celltype) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE)) %>%
  pivot_longer(
    cols = -celltype,
    names_to = "ref_celltype",
    values_to = "mean_prop"
  )

df_top5 <- df_summary %>%
  group_by(celltype) %>%
  slice_max(mean_prop, n = 5) %>%
  ungroup()
#color for waffle plots
spatial_colors <- c("Connecting_tubule" = "#2B7C40FF",
                    "Intercalated_cell"="#67AF5CFF",
                    "Principal_cell"="#B3E0A6FF",
                    "Proximal_tubule"="#2477B2FF",
                    "Thick_ascending_limb_of_Loop_of_Henle"="#76C1DEFF",
                    "Descending_vasa_recta_endothelium"="#81537FFF",
                    "Ascending_vasa_recta_endothelium"="#F9C5E9FF",
                    "Peritubular_capillary_endothelium"="#CA96B8FF",
                    "Epithelial_progenitor_cell"="#FAE48BFF",
                    "Fibroblast"="#3C2692FF",
                    "Myofibroblast"="#AE123AFF",
                    "Glomerular_endothelium"="#E4641EFF",
                    "Podocyte"="#F5A645FF",
                    "Immune_cells"="#EB73B3FF",
                    "Rest" = "#D5D5D5FF"
)

#waffle plots
plots <- df_top5 %>%
  group_split(celltype) %>%
  lapply(function(df){
    # each box = 1%
    vec <- round(df$mean_prop * 100)
    names(vec) <- df$ref_celltype
    
    rest <- 100 - sum(vec)
    if(rest > 0){
      vec <- c(vec, Rest = rest)
    }
    
    col <- spatial_colors[names(vec)]
    
    col[is.na(col)] <- spatial_colors["Rest"]
    
    waffle(
      parts = vec,
      rows = 10,                
      title = unique(df$celltype),
      colors = col,
      size = 0.5
    )
  })

wrap_plots(plots, ncol = 5) +
  plot_annotation(title = "Top 5 Reference Cell Proportions per Spatial Cell Type (1% per square)")

########################Jaccard function########################################
#reshape data
df <- meta_all
colnames(df)[1:2] <- c("spot_id", "celltype")
df_long <- df %>%
  pivot_longer(
    cols = -c(spot_id, celltype),
    names_to = "deconv_celltype",
    values_to = "proportion"
  ) %>%
  filter(deconv_celltype != "Epithelial_progenitor_cell")
#Top 3 deconvolution cell types per spot
df_summary <- df_long %>%
  group_by(spot_id) %>%
  slice_max(proportion, n = 3) %>%
  ungroup() %>%
  group_by(celltype, deconv_celltype) %>%
  summarise(mean_prop = mean(proportion), .groups = "drop")

top3_by_celltype <- df_summary %>%
  group_by(celltype) %>%
  slice_max(mean_prop, n = 3, with_ties = FALSE) %>%
  summarise(observed = list(deconv_celltype), .groups = "drop")
#Expected reference
expected_list <- list(
  "CT/IC" = c("Connecting_tubule", "Intercalated_cell"),
  "CT/PC" = c("Principal_cell", "Connecting_tubule"),
  "DCT" = "Connecting_tubule",
  "Glo" = c("Glomerular_endothelium", "Podocyte"),
  "IM/Fib" = c("Immune_cells", "Fibroblast", "Myofibroblast"),
  "mixed tubules" = c("Connecting_tubule", "Proximal_tubule"),
  "Myo" = "Myofibroblast",
  "PT" = "Proximal_tubule",
  "TAL" = "Thick_ascending_limb_of_Loop_of_Henle",
  "vEC/VSMC" = c(
    "Myofibroblast",
    "Ascending_vasa_recta_endothelium",
    "Descending_vasa_recta_endothelium",
    "Peritubular_capillary_endothelium"
  )
)

#Jaccard function
calc_jaccard <- function(obs, exp) {
  if (length(union(obs, exp)) == 0) return(NA_real_)
  length(intersect(obs, exp)) / length(union(obs, exp))
}
#Jaccard index
results_jaccard <- top3_by_celltype %>%
  mutate(
    expected = expected_list[celltype],
    jaccard = mapply(calc_jaccard, observed, expected)
  ) %>%
  mutate(
    observed = sapply(observed, paste, collapse = ", "),
    expected = sapply(expected, paste, collapse = ", ")
  )

print(results_jaccard)
#Visualization
ggplot(results_jaccard,
       aes(x = reorder(celltype, jaccard), y = jaccard)) +
  geom_col(fill = "#2E86C1") +
  ylim(0, 1) +
  labs(x = NULL, y = "Jaccard Index") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


