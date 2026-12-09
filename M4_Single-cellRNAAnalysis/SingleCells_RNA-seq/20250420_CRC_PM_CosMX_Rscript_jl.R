# CosMx data analysis using Seurat package ----
# Summaized script for share

# https://satijalab.org/seurat/reference/readnanostring

# load library
library(Seurat)
library(future)
plan("multisession", workers = 10)
library(ggplot2)
# BiocManager::install('glmGamPoi')
library(glmGamPoi)
library(tibble)
# remotes::install_github("Moonerss/scrubletR")
# pip install scrublet --use-pep517 --trusted-host pypi.org --trusted-host files.pythonhosted.org
library(scrubletR)
library(DoubletFinder)
library(dplyr)



# Load data ----
PM.obj <- LoadNanostring(data.dir = "/Volumes/JY_Choi/202409_CosMX/SMI-0413_JungyoonChoi_KUAH/3 Raw data/R6128_PM/", fov = "R6128_PM")

# The [[ operator can add columns to object metadata. This is a great place to stash QC stats
# grep(pattern = "^MT-", x = rownames(PM.obj@assays$Nanostring@features@.Data), value = TRUE)
# grep(pattern = "^COX", x = rownames(PM.obj@assays$Nanostring@features@.Data), value = TRUE)
# grep(pattern = "^ND", x = rownames(PM.obj@assays$Nanostring@features@.Data), value = TRUE)
# # no MT- genes either COX3, CYTB, ND1, ND2, ND3, DN4, ND4L, ND5, ND6, ATP6, ATP8, but COX1 and COX2 genes only
MT_genes <- c("COX1", "COX2")

PM.obj[["percent.mt"]] <- PercentageFeatureSet(PM.obj, features = MT_genes)

PM.obj@assays$Nanostring@layers$counts
# Visualize QC metrics as a violin plot
VlnPlot(PM.obj, features = c("nFeature_Nanostring", "nCount_Nanostring", "percent.mt"), pt.size = 0.1, ncol = 3)

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.
plot1 <- FeatureScatter(PM.obj, feature1 = "nCount_Nanostring", feature2 = "percent.mt")
plot2 <- FeatureScatter(PM.obj, feature1 = "nCount_Nanostring", feature2 = "nFeature_Nanostring")
plot1 + plot2

PM.obj <- subset(PM.obj, subset = nFeature_Nanostring > 100)

hist(PM.obj$nFeature_Nanostring, 
     main="Distribution of nFeature_Nanostring", 
     xlab="Number of Genes", 
     col="skyblue", 
     border="white")

PM.obj$nFeature_Nanostring %>% max() # 4298

ggplot(PM.obj@meta.data, aes(x=nFeature_Nanostring)) +
  geom_histogram(binwidth=100, fill="skyblue", color="black") +
  theme_minimal() + xlim(c(0,1500)) +
  labs(title="Distribution of nFeature_Nanostring", x="Number of Features", y="Count")




## Split rownames by underscore ----
PM.obj@meta.data$fov <- sapply(strsplit(rownames(PM.obj@meta.data), "_"), `[`, 2)
PM.obj@meta.data$cell_ID <- sapply(strsplit(rownames(PM.obj@meta.data), "_"), `[`, 1)

# Add unique_ID to merge data
PM.obj@meta.data$unique_ID <- paste0(PM.obj@meta.data$fov, "_", PM.obj@meta.data$cell_ID)

# Add metadata
# load cell spatial info
data_path <- '/Volumes/JY_Choi/202409_CosMX/SMI-0413_JungyoonChoi_KUAH/3 Raw data/R6128_PM/'
tx_meta_PM <- data.table::fread(paste0(data_path, 'R6128_PM_metadata_file.csv'))

# Add unique_ID to merge data
tx_meta_PM$unique_ID <- paste0(tx_meta_PM$fov, "_", tx_meta_PM$cell_ID)

# The cell number is different between PM.obj and tx_meta_PM
PM.obj@meta.data$unique_ID %>% length() # 124510
tx_meta_PM$unique_ID %>% length() # 124526


common_cell_ID <- intersect(PM.obj@meta.data$unique_ID, tx_meta_PM$unique_ID)
common_cell_ID %>% length() # 124510


# merge
PM.obj <- AddMetaData(PM.obj, metadata = tx_meta_PM[tx_meta_PM$unique_ID %in% common_cell_ID])



## Preprocessing and unsupervised analysis ----
PM.obj <- SCTransform(PM.obj, assay = "Nanostring", clip.range = c(-10, 10), verbose = FALSE)
PM.obj <- RunPCA(PM.obj, npcs = 30, features = rownames(PM.obj))
PM.obj <- RunUMAP(PM.obj, dims = 1:30)
PM.obj <- FindNeighbors(PM.obj, reduction = "pca", dims = 1:30)
PM.obj <- FindClusters(PM.obj, resolution = 0.3)



DimPlot(PM.obj)
FeaturePlot(PM.obj, features = c('EPCAM', 'KRT8', 'KRT18', 'KRT5', # Epithelial markers
                                      'MKI67', 'ENG', # proliferative and endothelial cell
                                      'COL3A1', 'COL1A2', 'ACTA2', 'BGN', 'A2M', 'ACKR1', # Fibroblast & stromal
                                      'PTPRC', 'CD3D', 'MS4A1', 'KLRF1',  # Immune cells
                                      'LYZ', 'SPP1', 'C1QC' , 'CXCL9', 'CCL5'
),
ncol = 5, cols = c("lightgrey", "red"))

# variable features 
top10 <- head(VariableFeatures(PM.obj), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(PM.obj)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2



## Finding differentially expressed features (cluster biomarkers) ----
# find markers for every cluster compared to all remaining cells, report only the positive ones
PM.markers <- FindAllMarkers(PM.obj, only.pos = TRUE)
PM.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)

PM.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2
VlnPlot(PM.obj, features = top2$gene)
VlnPlot(PM.obj, features = top2$gene, assay = "Nanostring", layer = "counts", pt.size = 0.1, y.max = 30) +
  NoLegend()

PM.obj@assays # 6195 features
PM.obj@images

ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = "glasbey")

# saveRDS(PM.obj, file = "/Volumes/JY_Choi/202409_CosMX/20241112_PM_Seurat_obj.rds")


## Load data (remove & SCTransform) ----
PM.obj <- readRDS("/Volumes/JY_Choi/202409_CosMX/20241112_PM_Seurat_obj.rds")

DimPlot(PM.obj, label = TRUE)

# Canonical marker genes
Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1", # Epithelial 
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2 # Macrophage 
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)

DotPlot(
  PM.obj,
  unique(unique(Canonical_genes)),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

# Immune genes 
Immune_genes <- c("PTPRC", # Immune cell (CD45)
                  "CD3D", "CD3E", "CD3G", # T cell
                  "CD4", "IL7R", # CD4 T cell
                  "CD8A", "CD8B", # CD8 T cell
                  "CD79A", "CD79B", "MS4A1", # B cell
                  "KLRF1", "FCGR3A", "NCAM1", "CD244", # NK cell
                  "LYZ", "S100A9", "S100A8", "CD14" # Myeloid cell
)

# examine 3000 variable features
PM.obj@assays$SCT@var.features
PM.obj@assays$SCT@var.features[which(PM.obj@assays$SCT@var.features %in% Immune_genes)]
# [1] "LYZ"    "S100A9" "CD14"   "S100A8" "IL7R"   "PTPRC"  "CD4"    "CD3E"   "CD3D"   "FCGR3A" "CD79B"  "CD79A"  "NCAM1"  "CD244" 
# [15] "CD8B"  

# highly variable features
# 20 most highly variable genes
top20 <- head(PM.obj@assays$SCT@var.features, 20)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(PM.obj) + ylim(0,35)
plot2 <- LabelPoints(plot = plot1, points = top20, repel = TRUE)
# plot2 <- LabelPoints(plot = plot1, points = Tcell_genes, repel = TRUE)
plot1 + plot2


FeaturePlot(PM.obj, features = c('EPCAM', 'KRT8', 'KRT18', 'KRT5', # Epithelial markers
                                 'MKI67', 'ENG', # proliferative and endothelial cell
                                 'COL3A1', 'COL1A2', 'ACTA2', 'BGN', 'A2M', 'ACKR1', # Fibroblast & stromal
                                 'PTPRC', 'CD3D', 'MS4A1', 'KLRF1',  # Immune cells
                                 'LYZ', 'SPP1', 'C1QC' , 'CXCL9', 'CCL5'),
            ncol = 6, cols = c("lightgrey", "red"))


# Finding differentially expressed features (cluster biomarkers)
# find markers for every cluster compared to all remaining cells, report only the positive ones
PM.markers <- FindAllMarkers(PM.obj, only.pos = TRUE)
PM.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)

PM.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2
VlnPlot(PM.obj, features = top2$gene, ncol = 6)
VlnPlot(PM.obj, features = top2$gene, assay = "Nanostring", layer = "counts", pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
VlnPlot(PM.obj, features = top2$gene, pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
PM.obj@assays$SCT@var.features[which(PM.obj@assays$SCT@var.features %in% top2$gene)]
# [1] "IGKC"     "IGHG1/2"  "COL1A1"   "IGKV4-1"  "OLFM4"    "COL3A1"   "FABP1"    "SERPINA1" "IRS2"     "IGF2"     "HLA-DRB" 
# [12] "HLA-DRA"  "KRT5"     "PIGR"     "C3"       "LIG4"     "PTEN"     "CEACAM6"  "CTSC"     "ELF3"     "IFITM1"   "CLDN4" 


ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = "glasbey")



# add patients number refer to fov
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(1,2)] <- 10
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(3,4)] <- 10
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(5,6)] <- 8
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(7,8)] <- 8
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(9)] <- 7
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(10,11)] <- 7
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(12,13)] <- 1
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(14)] <- 1
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(15,16)] <- 5
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(17,18)] <- 5
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(19,20)] <- 3
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(21,22)] <- 3
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(23,24)] <- 6
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(25,26)] <- 6
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(27,28)] <- 2
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(29,30)] <- 2
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(31,32)] <- 4
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(33,34)] <- 4
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(35,36)] <- 11
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(37,38)] <- 11
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(39,40)] <- 9
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(41,42)] <- 9
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(43,44)] <- 7
PM.obj@meta.data$patients %>% table()



# add type information refer to patients
PM.obj@meta.data$type[PM.obj@meta.data$patients %in% c(1,2,3,7,8,9)] <- "synchronous"
PM.obj@meta.data$type[PM.obj@meta.data$patients %in% c(4,5,6,10,11)] <- "metachronous"
PM.obj@meta.data$type %>% table()



# add tissue information refer to fov
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(1,2)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(3,4)] <- "lung"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(5,6)] <- "lung"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(7,8)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(9)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(10,11)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(12,13)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(14)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(15,16)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(17,18)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(19,20)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(21,22)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(23,24)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(25,26)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(27,28)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(29,30)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(31,32)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(33,34)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(35,36)] <- "lung"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(37,38)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(39,40)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(41,42)] <- "lung"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(43,44)] <- "lung"
PM.obj@meta.data$tissue %>% table()



# sanity check for clinical information
PM.obj@meta.data$clinical <- paste0(PM.obj@meta.data$fov, "_", PM.obj@meta.data$patients, "_", PM.obj@meta.data$type, "_", PM.obj@meta.data$tissue)
PM.obj@meta.data$clinical %>% table()

PM.obj@meta.data %>% head()
DimPlot(PM.obj, 
        reduction = "umap",
        split.by = "patients",
        ncol = 5,
        pt.size = 1) +
  ggtitle("Cells Grouped by Seurat Clusters")



# Finding differentially expressed features (cluster biomarkers)
# find markers for every cluster compared to all remaining cells, report only the positive ones
PM.markers <- FindAllMarkers(PM.obj, only.pos = TRUE)
PM.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)
PM.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 5) %>%
  ungroup() -> markers_5


# Heatmap with marker genes

DoHeatmap(PM.obj, features = markers_5$gene) + NoLegend()

DotPlot(
  PM.obj,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 0)) +
  coord_flip()

# RenameIdents
new.cluster.ids <- c("Epithelial",
                     "Fibroblast",
                     "2",
                     "3",
                     "4",
                     "Epithelial (CEACAM6+)",
                     "Epithelial (IGF2+)",
                     "Plasma cell",
                     "Epithelial (KRT5+)",
                     "Epithelial (IRS2+)",
                     "Epithelial (ELF3+)",
                     "Epithelial (OLFM4+)",
                     "Plasma cell",
                     "Hepatocytes",
                     "Plasma cell")
names(new.cluster.ids) <- levels(PM.obj)
PM.obj <- RenameIdents(PM.obj, new.cluster.ids)


DotPlot(
  PM.obj,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Fibroblast",
                                                                          "Smooth muscle cell",
                                                                          "T cell",
                                                                          "Macrophage",
                                                                          "Plasma cell",
                                                                          "Hepatocytes"))

DotPlot(PM.obj,
        c("EPCAM", "KRT8", 
          "CEACAM6", "IFITM1", "FABP1", "IGF2",
          "KRT5", "NKD1", "IRS2", "LIG4",
          "ELF3", "CLDN4", "OLFM4", "PIGR",
          "COL3A1", "COL1A1", "SPARC", 
          "CSPG4", "CT45A", "LINGO1",
          "PTPRC", "CD3D", 
          # "CCL5", "CD2", 
          "CD74", "HLA-DRB",
          "CTSC", "TREM2", "IGHG1/2", "IGKC", "SERPINA1", "C3", "HP"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

DimPlot(PM.obj, label = TRUE)


# ..... Visualization ----
PM.obj@meta.data
n2 <- 30 # Higher amount of hex colors
hex_codes2 <- hue_pal()(n2) # Identify hex codes
show_col(hex_codes2)
color_code_13 <- c(
  "Epithelial" = "green",       
  "Epithelial (CEACAM6+)" = "#00BA38",
  "Epithelial (IGF2+)" = "#00BF7D",
  "Epithelial (KRT5+)" = "#00C0AF",
  "Epithelial (IRS2+)" = "#00BCD8",
  "Epithelial (ELF3+)" = "#00B0F6",
  "Epithelial (OLFM4+)" = "#619CFF",
  "Fibroblast" = "#FF67A4",
  "Smooth muscle cell" = "#AEA200",
  "T cell" = "yellow",
  "Macrophage" = "pink",
  "Plasma cell" = "lightyellow",
  "Hepatocytes" = "#B385FF")

ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = "glasbey")
ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = color_code_13)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "1"),
             cols = color_code_13, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "3"),
             cols = color_code_13, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "8"),
             cols = color_code_13, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "26"),
             cols = color_code_13, size = 2, flip_xy = FALSE) # Hepatocytes
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "28"),
             cols = color_code_13, size = 2, flip_xy = FALSE) # Hepatocytes
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "14"),
             cols = color_code_13, size = 2, flip_xy = FALSE) # Hepatocytes



# Crop
PM.obj@meta.data %>% head()
PM.obj_fov01 <- subset(x = PM.obj, subset = fov == "1")
PM.obj_fov01

# note the clouds of TPSAB1 molecules denoting mast cells
ImageDimPlot(PM.obj, fov = "R6128_PM",
             cols = "polychrome", alpha = 0.3, molecules = c("KRT17", "IL7R", "TPSAB1"),
             mols.size = 0.3, nmols = 20000, border.color = "black", coord.fixed = FALSE, size = 0.5)

ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "7"),
             cols = "polychrome", alpha = 0.3, molecules = c("KRT17", "IL7R", "TPSAB1"),
             mols.size = 2, nmols = 20000, border.color = "black", coord.fixed = FALSE, size = 2, flip_xy = FALSE)





# ..... Subclustering of Immune cells ----
PM.obj_Immune <- subset(x = PM.obj, idents = c("T cell", "Macrophage"), invert = FALSE)
PM.obj_Immune
# An object of class Seurat
# 12390 features across 24032 samples within 2 assays 
# Active assay: SCT (6195 features, 3000 variable features)
# 3 layers present: counts, data, scale.data
# 1 other assay present: Nanostring
# 2 dimensional reductions calculated: pca, umap
# 1 spatial field of view present: R6128_PM

Idents(PM.obj_Immune) <- PM.obj_Immune@meta.data$SCT_snn_res.0.3

DimPlot(PM.obj_Immune, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("Immune cells (T cell & Macrophage)")


# Preprocessing and unsupervised analysis
options(future.globals.maxSize = 8000 * 1024^2) # maximum allowed size in bytes
PM.obj_Immune <- SCTransform(PM.obj_Immune, assay = "Nanostring", clip.range = c(-10, 10), verbose = FALSE)

mem.maxVSize() # 32768
PM.obj_Immune <- RunPCA(PM.obj_Immune, npcs = 30, features = rownames(PM.obj_Immune))
PM.obj_Immune <- RunUMAP(PM.obj_Immune, dims = 1:30)
PM.obj_Immune <- FindNeighbors(PM.obj_Immune, reduction = "pca", dims = 1:30)
PM.obj_Immune <- FindClusters(PM.obj_Immune, resolution = 0.3)

# save & load
# saveRDS(PM.obj_Immune, file = "/Volumes/JY_Choi/202409_CosMX/20241118_PM_Seurat_obj_Immune_subset.rds")
# PM.obj_Immune <- readRDS("/Volumes/JY_Choi/202409_CosMX/20241118_PM_Seurat_obj_Immune_subset.rds")

DimPlot(PM.obj_Immune, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("Immune cells (T cell & Macrophage)")

FeaturePlot(PM.obj_Immune, features = c("CD3D", "CD3E", "CD3G", # T cell
                                        "CD4", "IL7R", # CD4 T cell
                                        "CD8A", "CD8B" # CD8 T cell
),
ncol = 4, cols = c("lightgrey", "red"),
max.cutoff = 1)


# Finding differentially expressed features (cluster biomarkers)
# find markers for every cluster compared to all remaining cells, report only the positive ones
PM.Immune.markers <- FindAllMarkers(PM.obj_Immune, only.pos = TRUE)
PM.Immune.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)


PM.Immune.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 5) %>%
  ungroup() -> markers_5
write.table(markers_5, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411118_PM_Immune_Seurat_SCTransform_top5_markers.txt', 
            sep ='\t', quote = F,row.names = F)
PM.Immune.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 20) %>%
  ungroup() -> markers_20
write.table(markers_20, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411118_PM_Immune_Seurat_SCTransform_top20_markers.txt', 
            sep ='\t', quote = F,row.names = F)


PM.Immune.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2
VlnPlot(PM.obj_Immune, features = top2$gene, ncol = 6)
VlnPlot(PM.obj_Immune, features = top2$gene, assay = "Nanostring", layer = "counts", pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
VlnPlot(PM.obj_Immune, features = top2$gene, pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
PM.obj_Immune@assays$SCT@var.features[which(PM.obj_Immune@assays$SCT@var.features %in% top2$gene)]
# [1] "SPP1"   "COL1A1" "APOE"   "H3C2"   "COL3A1" "CTSB"   "CD74"   "AGR2"   "H3C10"  "PSAP"   "TMSB4X" "S100A6"
PM.obj_Immune@assays # 6195 features
PM.obj_Immune@images


ImageDimPlot(PM.obj_Immune, fov = "R6128_PM", axes = TRUE, cols = "glasbey")
ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = "glasbey")




# RenameIdents
new.immune.cluster.ids <- c("Macrophage",
                            "Dendritic cell",
                            "T cell",
                            "Macrophage",
                            "Intestinal goblet cell",
                            "Dendritic cell",
                            "Fibroblast",
                            "T cell (H3C2+)")
names(new.immune.cluster.ids) <- levels(PM.obj_Immune)
PM.obj_Immune <- RenameIdents(PM.obj_Immune, new.immune.cluster.ids)


DotPlot(
  PM.obj_Immune,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

Idents(object = PM.obj_Immune) <- factor(x = Idents(object = PM.obj_Immune), levels = c("T cell",
                                                                                        "T cell (H3C2+)",
                                                                                        "Dendritic cell",
                                                                                        "Macrophage",
                                                                                        "Intestinal goblet cell",
                                                                                        "Fibroblast"))

DotPlot(PM.obj_Immune,
        c("CD74", "IL7R", "CD3E", "CD3D", "CD4", "CD8B",
          "PSAP", "HLA-DRA", "IFI30", "SPP1", "CTSB",
          "CTSC", "TREM2",
          "AGR2", "ITLN1", "PTPRF",
          "COL1A1","POSTN",
          "H3C2", "H3C10"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

DimPlot(PM.obj_Immune, label = FALSE)



# Cell label transfer
PM.obj$Compartment <- Idents(PM.obj)
PM.obj_Immune$Compartment <- Idents(PM.obj_Immune)
for (i in levels(PM.obj_Immune$Compartment)){
  Cell_Labels <- names(PM.obj_Immune$Compartment[PM.obj_Immune$Compartment %in% i])
  PM.obj$Compartment <- as.character(PM.obj$Compartment)
  PM.obj$Compartment[names(PM.obj$Compartment) %in% Cell_Labels] <- i
  PM.obj$Compartment <- as.factor(PM.obj$Compartment)
}
# Set active identity as Compartment again
Idents(PM.obj) <- PM.obj$Compartment


DotPlot(PM.obj,
        c("CD74", "IL7R", "CD3E", "CD3D", "CD4", "CD8B",
          "PSAP", "APOE", "HLA-DRA", "IFI30", "LYZ", "SPP1", "CTSB",
          "CTSC", "SIGMAR1", "TREM2",
          "AGR2", "ITLN1", "PTPRF",
          "COL1A1", "COL3A1", "COL1A2", "POSTN", "COL6A3",
          "H3C2", "H3C10", "H3C8", "H4C3"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

DimPlot(PM.obj, label = FALSE)
DimPlot(PM.obj, label = TRUE)


Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Fibroblast",
                                                                          "Smooth muscle cell",
                                                                          "Connective tissue",
                                                                          "T cell",
                                                                          "T cell (H3C2+)",
                                                                          "Dendritic cell",
                                                                          "Macrophage",
                                                                          "Plasma cell",
                                                                          "Hepatocytes",
                                                                          "Intestinal goblet cell"))
types_2 <- levels(Idents(object = PM.obj))
PM.obj$type <- Idents(object = PM.obj)

# visualize UMAP cluster results
# color scale in ggplot2
library("scales")
n2 <- 16 # Higher amount of hex colors
hex_codes2 <- hue_pal()(n2) # Identify hex codes
for(x in c(1:16)) {
  assign(paste0("p",x), DimPlot(PM.obj,
                                cells.highlight = WhichCells(PM.obj, expression = type == types_2[x]),
                                cols.highlight = hex_codes2[x],
                                sizes.highlight = 2,
                                cols = "lightgrey",
                                order = TRUE) +
           ggtitle(types_2[x]) +
           NoLegend())
}
# library(ggpubr)
ggarrange(p1, p2, p3, p4, p5,
          p6, p7, p8, p9, p10,
          p11, p12, p13, p14, p15,
          p16,
          ncol = 6, nrow = 3)


# ..... Subclustering of Hepatocyes ----
PM.obj_Hepa <- subset(x = PM.obj, idents = c("Hepatocytes"), invert = FALSE)
PM.obj_Hepa
# An object of class Seurat 
# 12390 features across 912 samples within 2 assays 
# Active assay: SCT (6195 features, 3000 variable features)
# 3 layers present: counts, data, scale.data
# 1 other assay present: Nanostring
# 2 dimensional reductions calculated: pca, umap
# 1 spatial field of view present: R6128_PM

# Idents(PM.obj_Hepa) <- PM.obj_Hepa@meta.data$SCT_snn_res.0.3

DimPlot(PM.obj_Hepa, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("Hepatocytes")


# Preprocessing and unsupervised analysis
options(future.globals.maxSize = 8000 * 1024^2) # maximum allowed size in bytes
PM.obj_Hepa <- SCTransform(PM.obj_Hepa, assay = "Nanostring", clip.range = c(-10, 10), verbose = FALSE)

mem.maxVSize() # 32768
PM.obj_Hepa <- RunPCA(PM.obj_Hepa, npcs = 30, features = rownames(PM.obj_Hepa))
PM.obj_Hepa <- RunUMAP(PM.obj_Hepa, dims = 1:30)
PM.obj_Hepa <- FindNeighbors(PM.obj_Hepa, reduction = "pca", dims = 1:30)
PM.obj_Hepa <- FindClusters(PM.obj_Hepa, resolution = 0.3)

# save & load
# saveRDS(PM.obj_Hepa, file = "/Volumes/JY_Choi/202409_CosMX/20241118_PM_Seurat_obj_Hepatocytes_subset.rds")
# PM.obj_Hepa <- readRDS("/Volumes/JY_Choi/202409_CosMX/20241118_PM_Seurat_obj_Hepatocytes_subset.rds")

DimPlot(PM.obj_Hepa, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("Hepatocytes")



# Finding differentially expressed features (cluster biomarkers)
# find markers for every cluster compared to all remaining cells, report only the positive ones
PM.Hepa.markers <- FindAllMarkers(PM.obj_Hepa, only.pos = TRUE)
PM.Hepa.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)


PM.Hepa.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 5) %>%
  ungroup() -> markers_5
write.table(markers_5, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411118_PM_Hepatocytes_Seurat_SCTransform_top5_markers.txt', 
            sep ='\t', quote = F,row.names = F)
PM.Hepa.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 20) %>%
  ungroup() -> markers_20
write.table(markers_20, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411118_PM_Hepatocytes_Seurat_SCTransform_top20_markers.txt', 
            sep ='\t', quote = F,row.names = F)


PM.Hepa.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2
VlnPlot(PM.obj_Hepa, features = top2$gene, ncol = 6)
VlnPlot(PM.obj_Hepa, features = top2$gene, assay = "Nanostring", layer = "counts", pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
VlnPlot(PM.obj_Hepa, features = top2$gene, pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
PM.obj_Hepa@assays$SCT@var.features[which(PM.obj_Hepa@assays$SCT@var.features %in% top2$gene)]
# [1] "SPP1"   "COL1A1" "APOE"   "H3C2"   "COL3A1" "CTSB"   "CD74"   "AGR2"   "H3C10"  "PSAP"   "TMSB4X" "S100A6"
PM.obj_Hepa@assays # 6195 features
PM.obj_Hepa@images


ImageDimPlot(PM.obj_Hepa, fov = "R6128_PM", axes = TRUE, cols = "glasbey")
ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = "glasbey")




# RenameIdents
new.Hepa.cluster.ids <- c("Alveolar cells",
                          "Hepatocytes",
                          "Hepatocytes",
                          "Hepatocytes",
                          "Fibroblast")
names(new.Hepa.cluster.ids) <- levels(PM.obj_Hepa)
PM.obj_Hepa <- RenameIdents(PM.obj_Hepa, new.Hepa.cluster.ids)


DotPlot(
  PM.obj_Hepa,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

Idents(object = PM.obj_Hepa) <- factor(x = Idents(object = PM.obj_Hepa), levels = c("Alveolar cells",
                                                                                    "Respiratory epithelial cell",
                                                                                    "Hepatocytes",
                                                                                    "Platelets",
                                                                                    "Fibroblast"))

DotPlot(PM.obj_Hepa,
        c("NAPSA", "MUC1", "CXCL17",
          "CXCL6",
          "APOA1", "APOC3", "HPX",
          "F2RL3",
          "COL3A1", "C7"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

DimPlot(PM.obj_Hepa, label = FALSE)



# Cell label transfer
PM.obj$Compartment <- Idents(PM.obj)
PM.obj_Hepa$Compartment <- Idents(PM.obj_Hepa)
for (i in levels(PM.obj_Hepa$Compartment)){
  Cell_Labels <- names(PM.obj_Hepa$Compartment[PM.obj_Hepa$Compartment %in% i])
  PM.obj$Compartment <- as.character(PM.obj$Compartment)
  PM.obj$Compartment[names(PM.obj$Compartment) %in% Cell_Labels] <- i
  PM.obj$Compartment <- as.factor(PM.obj$Compartment)
}
# Set active identity as Compartment again
Idents(PM.obj) <- PM.obj$Compartment


DotPlot(PM.obj,
        c("EPCAM", "KRT8", 
          "CEACAM6", "IFITM1", "FABP1", "IGF2",
          "KRT5", "NKD1", "IRS2", "LIG4",
          "ELF3", "CLDN4", "OLFM4", "PIGR",
          "COL3A1", "COL1A1", "SPARC",
          "CSPG4", "CT45A", "LINGO1",
          "PTPRC", "IL7R", "CD3E", "CD3D",
          "H3C2", "H3C10",
          "CD74", "HLA-DRB",
          "PSAP",
          "CTSC", "TREM2", "IGHG1/2", "IGKC",
          "AGR2", "ITLN1", "PTPRF",
          "SERPINA1", "C3", "HP",
          "NAPSA", "MUC1", "CXCL17",
          "CXCL6",
          "F2RL3",
          "APOA1", "HPX"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()





DimPlot(PM.obj, label = FALSE)
DimPlot(PM.obj, label = TRUE)

PM.obj_Hepa2 <- subset(x = PM.obj, idents = c("Alveolar cells",
                                              "Respiratory epithelial cell",
                                              "Hepatocytes",
                                              "Platelets"
))
DimPlot(PM.obj_Hepa2, label = TRUE)
# PM.obj_Hepa2 <- subset(x = PM.obj, idents = c(
#                                               "Respiratory epithelial cell",
#                                               "Hepatocytes",
#                                               "Platelets"
# ))
# DimPlot(PM.obj_Hepa2, label = TRUE, cols = c("#7CAE02", "#01C0C4", "#C77DFF"))


levels(Idents(PM.obj))
Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Fibroblast",
                                                                          "Smooth muscle cell",
                                                                          "T cell",
                                                                          "T cell (H3C2+)",
                                                                          "Dendritic cell",
                                                                          "Macrophage",
                                                                          "Plasma cell",
                                                                          "Intestinal goblet cell",
                                                                          "Alveolar cells",
                                                                          "Respiratory epithelial cell",
                                                                          "Platelets",
                                                                          "Hepatocytes"))
types_2 <- levels(Idents(object = PM.obj))
PM.obj$type <- Idents(object = PM.obj)

# visualize UMAP cluster results
# color scale in ggplot2
library("scales")
n2 <- 19 # Higher amount of hex colors
hex_codes2 <- hue_pal()(n2) # Identify hex codes
for(x in c(1:19)) {
  assign(paste0("p",x), DimPlot(PM.obj,
                                cells.highlight = WhichCells(PM.obj, expression = type == types_2[x]),
                                cols.highlight = hex_codes2[x],
                                sizes.highlight = 2,
                                cols = "lightgrey",
                                order = TRUE) +
           ggtitle(types_2[x]) +
           NoLegend())
}
# library(ggpubr)
ggarrange(p1, p2, p3, p4, p5,
          p6, p7, p8, p9, p10,
          p11, p12, p13, p14, p15,
          p16, p17, p18, p19,
          ncol = 5, nrow = 4)


Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Fibroblast",
                                                                          "Smooth muscle cell",
                                                                          "T cell",
                                                                          "T cell (H3C2+)",
                                                                          "Dendritic cell",
                                                                          "Macrophage",
                                                                          "Plasma cell",
                                                                          "Intestinal goblet cell",
                                                                          "Alveolar cells",
                                                                          "Respiratory epithelial cell",
                                                                          "Platelets",
                                                                          "Hepatocytes")[19:1])
DotPlot(PM.obj,
        c("EPCAM", "KRT8", 
          "CEACAM6", "IFITM1", "FABP1", "IGF2",
          "KRT5", "NKD1", "IRS2", "LIG4",
          "ELF3", "CLDN4", "OLFM4", "PIGR",
          "COL3A1", "COL1A1", "SPARC",
          "CSPG4", "CT45A", "LINGO1",
          "PTPRC", "IL7R", "CD3E", "CD3D",
          "H3C2", "H3C10",
          "CD74", "HLA-DRB",
          "PSAP",
          "CTSC", "TREM2", "IGHG1/2", "IGKC",
          "AGR2", "ITLN1", "PTPRF",
          "SERPINA1", "C3", "HP",
          "NAPSA", "MUC1", "CXCL17",
          "CXCL6",
          "F2RL3",
          "APOA1", "HPX"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))




# ..... Subclustering of (2,3,4 clusters) ----
PM.obj_234 <- subset(x = PM.obj, idents = c("2", "3", "4"), invert = FALSE)

DimPlot(PM.obj_234, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("cluster 2,3,4")


# Preprocessing and unsupervised analysis
options(future.globals.maxSize = 8000 * 1024^2) # maximum allowed size in bytes
PM.obj_234 <- SCTransform(PM.obj_234, assay = "Nanostring", clip.range = c(-10, 10), verbose = FALSE)

mem.maxVSize() # 32768
PM.obj_234 <- RunPCA(PM.obj_234, npcs = 30, features = rownames(PM.obj_234))
PM.obj_234 <- RunUMAP(PM.obj_234, dims = 1:30)
PM.obj_234 <- FindNeighbors(PM.obj_234, reduction = "pca", dims = 1:30)
PM.obj_234 <- FindClusters(PM.obj_234, resolution = 0.3)

# save & load
# saveRDS(PM.obj_234, file = "/Volumes/JY_Choi/202409_CosMX/20241121_PM_Seurat_obj_234_subset.rds")
# PM.obj_234 <- readRDS("/Volumes/JY_Choi/202409_CosMX/20241121_PM_Seurat_obj_234_subset.rds")

DimPlot(PM.obj_234, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("subclustering of 2,3,4")

FeaturePlot(PM.obj_234, features = c("CD3D", "CD3E", "CD3G", # T cell
                                     "CD4", "IL7R", # CD4 T cell
                                     "CD8A", "CD8B" # CD8 T cell
),
ncol = 4, cols = c("lightgrey", "red"),
max.cutoff = 1)

# Canonical marker genes
Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1", # Epithelial 
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)

DotPlot(
  PM.obj_234,
  unique(unique(Canonical_genes)),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()



# add patients number refer to fov
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(1,2)] <- 10
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(3,4)] <- 10
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(5,6)] <- 8
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(7,8)] <- 8
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(9)] <- 7
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(10,11)] <- 7
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(12,13)] <- 1
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(14)] <- 1
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(15,16)] <- 5
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(17,18)] <- 5
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(19,20)] <- 3
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(21,22)] <- 3
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(23,24)] <- 6
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(25,26)] <- 6
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(27,28)] <- 2
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(29,30)] <- 2
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(31,32)] <- 4
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(33,34)] <- 4
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(35,36)] <- 11
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(37,38)] <- 11
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(39,40)] <- 9
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(41,42)] <- 9
PM.obj_234@meta.data$patients[PM.obj_234@meta.data$fov %in% c(43,44)] <- 7
PM.obj_234@meta.data$patients %>% table()


table(Idents(PM.obj_234))
table(Idents(PM.obj_234), PM.obj_234@meta.data$patients)

# Finding differentially expressed features (cluster biomarkers)
# find markers for every cluster compared to all remaining cells, report only the positive ones
PM.234.markers <- FindAllMarkers(PM.obj_234, only.pos = TRUE)
PM.234.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)


PM.234.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 5) %>%
  ungroup() -> markers_5
write.table(markers_5, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411121_PM_234_Seurat_SCTransform_top5_markers.txt', 
            sep ='\t', quote = F,row.names = F)
PM.234.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 20) %>%
  ungroup() -> markers_20
write.table(markers_20, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411121_PM_234_Seurat_SCTransform_top20_markers.txt', 
            sep ='\t', quote = F,row.names = F)


PM.234.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2
VlnPlot(PM.obj_234, features = top2$gene, ncol = 6)
VlnPlot(PM.obj_234, features = top2$gene, assay = "Nanostring", layer = "counts", pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
VlnPlot(PM.obj_234, features = top2$gene, pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
PM.obj_234@assays$SCT@var.features[which(PM.obj_234@assays$SCT@var.features %in% top2$gene)]
# [1] "CXCL8"   "APOE"    "CD74"    "COL1A1"  "COL3A1"  "HLA-DRA" "G0S2"    "IGF2"    "AGR2"    "PTEN"    "TMSB4X"  "S100A6"  "NKD1"   
# [14] "OXR1"    "TACR3" 
PM.obj_234@assays # 6195 features
PM.obj_234@images


ImageDimPlot(PM.obj_234, fov = "R6128_PM", axes = TRUE, cols = "glasbey")
ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = "glasbey")




# RenameIdents
new.234.cluster.ids <- c("Epithelial (Low quality)",
                         "Macrophage",
                         "Epithelial (NKD1+)",
                         "T cell",
                         "Epithelial (CTSC+)",
                         "Epithelial (S100A6+)",
                         "Monocytes",
                         "Fibroblast",
                         "Unknown")
names(new.234.cluster.ids) <- levels(PM.obj_234)
PM.obj_234 <- RenameIdents(PM.obj_234, new.234.cluster.ids)


DotPlot(
  PM.obj_234,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

Idents(object = PM.obj_234) <- factor(x = Idents(object = PM.obj_234), levels = c("Epithelial (NKD1+)",
                                                                                  "Epithelial (CTSC+)",
                                                                                  "Epithelial (S100A6+)",
                                                                                  "Epithelial (Low quality)",
                                                                                  "Fibroblast",
                                                                                  "T cell",
                                                                                  "Monocytes",
                                                                                  "Macrophage",
                                                                                  "Unknown"))

DotPlot(PM.obj_234,
        c("CD74", "IL7R", "CD3E", "CD3D", "CD4", "CD8B",
          "PSAP", "HLA-DRA", "IFI30", "SPP1", "CTSB",
          "CTSC", "TREM2",
          "AGR2", "ITLN1", "PTPRF",
          "COL1A1","POSTN",
          "H3C2", "H3C10"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1", # Epithelial 
                     "NKD1", "CTSC", "S100A6",
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", "CXCL8", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)

DotPlot(
  PM.obj_234,
  unique(unique(Canonical_genes)),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))

DimPlot(PM.obj_234, label = FALSE)



# Cell label transfer
PM.obj$Compartment <- Idents(PM.obj)
PM.obj_234$Compartment <- Idents(PM.obj_234)
for (i in levels(PM.obj_234$Compartment)){
  Cell_Labels <- names(PM.obj_234$Compartment[PM.obj_234$Compartment %in% i])
  PM.obj$Compartment <- as.character(PM.obj$Compartment)
  PM.obj$Compartment[names(PM.obj$Compartment) %in% Cell_Labels] <- i
  PM.obj$Compartment <- as.factor(PM.obj$Compartment)
}
# Set active identity as Compartment again
Idents(PM.obj) <- PM.obj$Compartment

DotPlot(PM.obj,
        c("CD74", "IL7R", "CD3E", "CD3D", "CD4", "CD8B",
          "PSAP", "APOE", "HLA-DRA", "IFI30", "LYZ", "SPP1", "CTSB",
          "CTSC", "SIGMAR1", "TREM2",
          "AGR2", "ITLN1", "PTPRF",
          "COL1A1", "COL3A1", "COL1A2", "POSTN", "COL6A3",
          "H3C2", "H3C10", "H3C8", "H4C3"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

DimPlot(PM.obj, label = FALSE)
DimPlot(PM.obj, label = TRUE)

levels(Idents(PM.obj))
Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Epithelial (NKD1+)",
                                                                          "Epithelial (CTSC+)",
                                                                          "Epithelial (S100A6+)",
                                                                          "Epithelial (Low quality)",
                                                                          "Fibroblast",
                                                                          "T cell",
                                                                          "Monocytes",
                                                                          "Macrophage",
                                                                          "Plasma cell",
                                                                          "Hepatocytes",
                                                                          "Alveolar cells",
                                                                          "Unknown"))
types_2 <- levels(Idents(object = PM.obj))
PM.obj$type <- Idents(object = PM.obj)

# visualize UMAP cluster results
# color scale in ggplot2
library("scales")
n2 <- 19 # Higher amount of hex colors
hex_codes2 <- hue_pal()(n2) # Identify hex codes
for(x in c(1:19)) {
  assign(paste0("p",x), DimPlot(PM.obj,
                                cells.highlight = WhichCells(PM.obj, expression = type == types_2[x]),
                                cols.highlight = hex_codes2[x],
                                sizes.highlight = 2,
                                cols = "lightgrey",
                                order = TRUE) +
           ggtitle(types_2[x]) +
           NoLegend())
}
# library(ggpubr)
ggarrange(p1, p2, p3, p4, p5,
          p6, p7, p8, p9, p10,
          p11, p12, p13, p14, p15,
          p16, p17, p18, p19,
          ncol = 7, nrow = 3)

Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Epithelial (NKD1+)",
                                                                          "Epithelial (CTSC+)",
                                                                          "Epithelial (S100A6+)",
                                                                          "Epithelial (Low quality)",
                                                                          "Fibroblast",
                                                                          "T cell",
                                                                          "Monocytes",
                                                                          "Macrophage",
                                                                          "Plasma cell",
                                                                          "Hepatocytes",
                                                                          "Alveolar cells",
                                                                          "Unknown")[19:1])
Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IGF2", "KRT5", "IRS2", "ELF3", "OLFM4", # "IFITM1", "FABP1", # Epithelial 
                     "NKD1", "CTSC", "S100A6",
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", "CXCL8", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)
DotPlot(PM.obj,
        unique(Canonical_genes),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))




# ..... Subclustering of Fibroblast ----
PM.obj_Fibro <- subset(x = PM.obj, idents = c("Fibroblast"), invert = FALSE)

DimPlot(PM.obj_Fibro, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("cluster Fibroblast")


# Preprocessing and unsupervised analysis
options(future.globals.maxSize = 8000 * 1024^2) # maximum allowed size in bytes
PM.obj_Fibro <- SCTransform(PM.obj_Fibro, assay = "Nanostring", clip.range = c(-10, 10), verbose = FALSE)

mem.maxVSize() # 32768
PM.obj_Fibro <- RunPCA(PM.obj_Fibro, npcs = 30, features = rownames(PM.obj_Fibro))
PM.obj_Fibro <- RunUMAP(PM.obj_Fibro, dims = 1:30)
PM.obj_Fibro <- FindNeighbors(PM.obj_Fibro, reduction = "pca", dims = 1:30)
PM.obj_Fibro <- FindClusters(PM.obj_Fibro, resolution = 0.3)

# save & load
# saveRDS(PM.obj_Fibro, file = "/Volumes/JY_Choi/202409_CosMX/20241122_PM_Seurat_obj_Fibro_subset.rds")
# PM.obj_Fibro <- readRDS("/Volumes/JY_Choi/202409_CosMX/20241122_PM_Seurat_obj_Fibro_subset.rds")

DimPlot(PM.obj_Fibro, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("subclustering of Fibroblast")
DimPlot(PM.obj_Fibro, 
        reduction = "umap",
        pt.size = 1, label = TRUE) +
  ggtitle("subclustering of Fibroblast")

FeaturePlot(PM.obj_234, features = c("CD3D", "CD3E", "CD3G", # T cell
                                     "CD4", "IL7R", # CD4 T cell
                                     "CD8A", "CD8B" # CD8 T cell
),
ncol = 4, cols = c("lightgrey", "red"),
max.cutoff = 1)

# Canonical marker genes
Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1", # Epithelial 
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)

DotPlot(
  PM.obj_Fibro,
  unique(unique(Canonical_genes)),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()



# Finding differentially expressed features (cluster biomarkers)
# find markers for every cluster compared to all remaining cells, report only the positive ones
PM.Fibro.markers <- FindAllMarkers(PM.obj_Fibro, only.pos = TRUE)
PM.Fibro.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)


PM.Fibro.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 5) %>%
  ungroup() -> markers_5
write.table(markers_5, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411122_PM_Fibro_Seurat_SCTransform_top5_markers.txt', 
            sep ='\t', quote = F,row.names = F)
PM.Fibro.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 20) %>%
  ungroup() -> markers_20
write.table(markers_20, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411122_PM_Fibro_Seurat_SCTransform_top20_markers.txt', 
            sep ='\t', quote = F,row.names = F)

DotPlot(
  PM.obj_Fibro,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))
table(Idents(PM.obj_Fibro))

DotPlot(
  PM.obj_Fibro,
  c("VWF", "ACE", "CD62P", "PECAM1", "VCAM1", "ICAM1", "ICAM2", "CD47", "SELE", "CDH5", "NECTIN2", "ESAM", "ITGB3", "CD151", "CD248", "MCAM", "ITGA4", 
    "LYVE1", "CCL21", "CLDN5"), # Lymphatic endothelial
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))


PM.Fibro.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2
VlnPlot(PM.obj_Fibro, features = top2$gene, ncol = 6)
VlnPlot(PM.obj_Fibro, features = top2$gene, assay = "Nanostring", layer = "counts", pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
VlnPlot(PM.obj_Fibro, features = top2$gene, pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
PM.obj_Fibro@assays$SCT@var.features[which(PM.obj_Fibro@assays$SCT@var.features %in% top2$gene)]
# [1] "CCL21"   "CXCL14"  "C7"      "FOS"     "CD74"    "PLVAP"   "MGP"     "HLA-DRA" "COX1"    "COX2"    "PTEN"    "IFI6"    "HSPG2"  
# [14] "CTSC"    "PTGDS"   "COL1A1"  "VPS29"   "COL6A3"  "RUNX3"   "MMP14"   "ADGRG3" 
PM.obj_Fibro@assays # 6195 features
PM.obj_Fibro@images


ImageDimPlot(PM.obj_Fibro, fov = "R6128_PM", axes = TRUE, cols = "glasbey")
ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = "glasbey")




# RenameIdents
new.Fibro.cluster.ids <- c("Fibroblast",
                           "Fibroblast",
                           "Endothelial",
                           "myCAF",
                           "apCAF",
                           "Fibroblast",
                           "Fibroblast",
                           "Fibroblast",
                           "Fibroblast",
                           "Fibroblast",
                           "Endothelial (Lymphatic)")
names(new.Fibro.cluster.ids) <- levels(PM.obj_Fibro)
PM.obj_Fibro <- RenameIdents(PM.obj_Fibro, new.Fibro.cluster.ids)


DotPlot(
  PM.obj_Fibro,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

Idents(object = PM.obj_Fibro) <- factor(x = Idents(object = PM.obj_Fibro), levels = c("Fibroblast",
                                                                                      "myCAF",
                                                                                      "apCAF",
                                                                                      "Endothelial",
                                                                                      "Endothelial (Lymphatic)"))

Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1", # Epithelial 
                     "NKD1", "CTSC", "S100A6",
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", "CXCL8", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)

DotPlot(
  PM.obj_Fibro,
  unique(unique(Canonical_genes)),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))

DimPlot(PM.obj_Fibro, label = FALSE)

# CAF and iCAF myCAF

FeaturePlot(PM.obj_Fibro, features = c("ACTA2", "IL6", "POSTN", "VIM", "PTAFR", "PDGFRA", "PDPN", "CD70", # PTAFR (PAF)
                                       "ITGA5", "MME", "C5AR2", "CD74", # ITGA5 (CD49E), GPR77 (C5AR2), MME (CD10)
                                       "MCAM", "CAV1", "SAA3P", # MCAM (CD146)
                                       "FN1", "COL1A1", "CTHRC1", "MMP11", "TAGLN", "COL1A2", "COL3A1", "MAFB", "ISG15", # myCAF 
                                       "CXCL8", "CSF3", # iCAF
                                       "CD74", "HLA-DRB", "HLA-DRA", "HLA-DPA1", "HLA-DPB1"),
            ncol = 6, cols = c("lightgrey", "red"))

DotPlot(
  PM.obj_Fibro,
  c("ACTA2", "IL6", "POSTN", "VIM", "PTAFR", "PDGFRA", "PDPN", "CD70", # PTAFR (PAF)
    "ITGA5", "MME", "C5AR2", # ITGA5 (CD49E), GPR77 (C5AR2), MME (CD10)
    "CAV1", "SAA3P", # MCAM (CD146)
    "FN1", "COL1A1", "CTHRC1", "MMP11", "MMP9", "TAGLN", "COL1A2", "COL3A1", "MAFB", "ISG15", # myCAF 
    "CXCL8", "CSF3", "CD74", # iCAF
    "HLA-DRB", "HLA-DRA", "HLA-DPA1", "HLA-DPB1",
    "VWF", "PECAM1", "MCAM", "PLVAP", "LYVE1", "CCL21", "CLDN5"),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))
PM.obj_Fibro

# smooth muscle module score
FeaturePlot(PM.obj_Fibro, features = c("ACTA2", "CALD1", "CDH5", "TAGLN", "SMCC"),
            ncol = 6, cols = c("lightgrey", "red"))
c("ACTA2", "CALD1", "CDH5", "TAGLN", "SMMHC")
PM.obj_Fibro <- AddModuleScore(
  PM.obj_Fibro,
  list(c("ACTA2", "CALD1", "CDH5", "TAGLN")),
  pool = NULL,
  nbin = 24,
  ctrl = 5,
  k = FALSE,
  assay = NULL,
  name = "smooth_muscle_module_score",
  seed = 1
)
PM.obj_Fibro@meta.data$smooth_muscle_module_score1
FeaturePlot(object = PM.obj_Fibro, features = "smooth_muscle_module_score1", cols = c("gray", "red"))



# Cell label transfer
PM.obj$Compartment <- Idents(PM.obj)
PM.obj_Fibro$Compartment <- Idents(PM.obj_Fibro)
for (i in levels(PM.obj_Fibro$Compartment)){
  Cell_Labels <- names(PM.obj_Fibro$Compartment[PM.obj_Fibro$Compartment %in% i])
  PM.obj$Compartment <- as.character(PM.obj$Compartment)
  PM.obj$Compartment[names(PM.obj$Compartment) %in% Cell_Labels] <- i
  PM.obj$Compartment <- as.factor(PM.obj$Compartment)
}
# Set active identity as Compartment again
Idents(PM.obj) <- PM.obj$Compartment

DotPlot(PM.obj,
        c("CD74", "IL7R", "CD3E", "CD3D", "CD4", "CD8B",
          "PSAP", "APOE", "HLA-DRA", "IFI30", "LYZ", "SPP1", "CTSB",
          "CTSC", "SIGMAR1", "TREM2",
          "AGR2", "ITLN1", "PTPRF",
          "COL1A1", "COL3A1", "COL1A2", "POSTN", "COL6A3",
          "H3C2", "H3C10", "H3C8", "H4C3"),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()

DimPlot(PM.obj, label = FALSE)
DimPlot(PM.obj, label = TRUE)

levels(Idents(PM.obj))
Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Epithelial (NKD1+)",
                                                                          "Epithelial (CTSC+)",
                                                                          "Epithelial (S100A6+)",
                                                                          "Epithelial (Low quality)",
                                                                          "Fibroblast",
                                                                          "Endothelial",
                                                                          "T cell",
                                                                          "Monocytes",
                                                                          "Macrophage",
                                                                          "Plasma cell",
                                                                          "Hepatocytes",
                                                                          "Alveolar cells",
                                                                          "Unknown"))
types_2 <- levels(Idents(object = PM.obj))
PM.obj$type <- Idents(object = PM.obj)

# visualize UMAP cluster results
# color scale in ggplot2
library("scales")
n2 <- 20 # Higher amount of hex colors
hex_codes2 <- hue_pal()(n2) # Identify hex codes
for(x in c(1:20)) {
  assign(paste0("p",x), DimPlot(PM.obj,
                                cells.highlight = WhichCells(PM.obj, expression = type == types_2[x]),
                                cols.highlight = hex_codes2[x],
                                sizes.highlight = 2,
                                cols = "lightgrey",
                                order = TRUE) +
           ggtitle(types_2[x]) +
           NoLegend())
}
# library(ggpubr)
ggarrange(p1, p2, p3, p4, p5,
          p6, p7, p8, p9, p10,
          p11, p12, p13, p14, p15,
          p16, p17, p18, p19, p20,
          ncol = 7, nrow = 3)

Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Epithelial (NKD1+)",
                                                                          "Epithelial (CTSC+)",
                                                                          "Epithelial (S100A6+)",
                                                                          "Epithelial (Low quality)",
                                                                          "Fibroblast",
                                                                          "Endothelial",
                                                                          "T cell",
                                                                          "Monocytes",
                                                                          "Macrophage",
                                                                          "Plasma cell",
                                                                          "Hepatocytes",
                                                                          "Alveolar cells",
                                                                          "Unknown")[20:1])
Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IGF2", "KRT5", "IRS2", "ELF3", "OLFM4", # "IFITM1", "FABP1", # Epithelial 
                     "NKD1", "CTSC", "S100A6",
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "VWF", "PECAM", "ICAM2", "CDH5", "ESAM", "CD151", "MCAM",
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", "CXCL8", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)
DotPlot(PM.obj,
        unique(Canonical_genes),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))


# ..... Subclustering of Macrophage ----
PM.obj_Macro <- subset(x = PM.obj, idents = c("Macrophage"), invert = FALSE)

DimPlot(PM.obj_Macro, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("cluster Fibroblast")


# Preprocessing and unsupervised analysis
options(future.globals.maxSize = 8000 * 1024^2) # maximum allowed size in bytes
PM.obj_Macro <- SCTransform(PM.obj_Macro, assay = "Nanostring", clip.range = c(-10, 10), verbose = FALSE)

mem.maxVSize() # 32768
PM.obj_Macro <- RunPCA(PM.obj_Macro, npcs = 30, features = rownames(PM.obj_Macro))
PM.obj_Macro <- RunUMAP(PM.obj_Macro, dims = 1:30)
PM.obj_Macro <- FindNeighbors(PM.obj_Macro, reduction = "pca", dims = 1:30)
PM.obj_Macro <- FindClusters(PM.obj_Macro, resolution = 0.3)

# save & load
# saveRDS(PM.obj_Macro, file = "/Volumes/JY_Choi/202409_CosMX/20241122_PM_Seurat_obj_Macro_subset.rds")
# PM.obj_Macro <- readRDS("/Volumes/JY_Choi/202409_CosMX/20241122_PM_Seurat_obj_Macro_subset.rds")

DimPlot(PM.obj_Macro, 
        reduction = "umap",
        pt.size = 1) +
  ggtitle("subclustering of Macrophage")
DimPlot(PM.obj_Macro, 
        reduction = "umap",
        pt.size = 1, label = TRUE) +
  ggtitle("subclustering of Macrophage")


# Canonical marker genes
Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1", # Epithelial 
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)

DotPlot(
  PM.obj_Macro,
  unique(unique(Canonical_genes)),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))



# Finding differentially expressed features (cluster biomarkers)
# find markers for every cluster compared to all remaining cells, report only the positive ones
PM.Macro.markers <- FindAllMarkers(PM.obj_Macro, only.pos = TRUE)
PM.Macro.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)


PM.Macro.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 5) %>%
  ungroup() -> markers_5
write.table(markers_5, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411122_PM_Macro_Seurat_SCTransform_top5_markers.txt', 
            sep ='\t', quote = F,row.names = F)
PM.Macro.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 20) %>%
  ungroup() -> markers_20
write.table(markers_20, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411122_PM_Macro_Seurat_SCTransform_top20_markers.txt', 
            sep ='\t', quote = F,row.names = F)

DotPlot(
  PM.obj_Macro,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))
table(Idents(PM.obj_Fibro))

DotPlot(
  PM.obj_Macro,
  c("TREM2", "GBP1", "INHBA",
    "SPP1", "APOE", "GPX1", "VEGFB", "MMP9", # M2 macrophage
    "C1QA", "C1QB", "C1QC", "FCGR3A", # monocyte-derived macrophage origin
    "TNFSF13", "CXCL9", "CCL24", "HLA-DRA", "HLA-DRB", "HLA-DPA1", # inflammation associated chemokine, MHC molecule
    "FOLR2", "CD36", "CD68", "CD163", # antigen presenting
    "FCN1", "VCAN",
    "IL1A", "IL1B", "IL1RN", "IL6" # immunosuppressive factors
  ),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))


PM.Macro.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2
VlnPlot(PM.obj_Macro, features = top2$gene, ncol = 6)
VlnPlot(PM.obj_Macro, features = top2$gene, assay = "Nanostring", layer = "counts", pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
VlnPlot(PM.obj_Macro, features = top2$gene, pt.size = 0.1, y.max = 30, ncol = 6) +
  NoLegend()
PM.obj_Macro@assays$SCT@var.features[which(PM.obj_Macro@assays$SCT@var.features %in% top2$gene)]
# [1] "SPP1"   "MMP12"  "CHI3L1" "PTEN"   "TIMP1"  "POSTN"  "COX1"   "COX2"   "VPS29"  "GLUL"  
PM.obj_Macro@assays # 6195 features
PM.obj_Macro@images


ImageDimPlot(PM.obj_Macro, fov = "R6128_PM", axes = TRUE, cols = "glasbey")
ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = "glasbey")




# RenameIdents
new.Macro.cluster.ids <- c("Macrophage",
                           "Macrophage",
                           "Macrophage",
                           "Macrophage",
                           "Macrophage (SPP1+)",
                           "Fibroblast")
names(new.Macro.cluster.ids) <- levels(PM.obj_Macro)
PM.obj_Macro <- RenameIdents(PM.obj_Macro, new.Macro.cluster.ids)


DotPlot(
  PM.obj_Macro,
  unique(markers_5$gene),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90)) 

Idents(object = PM.obj_Macro) <- factor(x = Idents(object = PM.obj_Macro), levels = c("Macrophage",
                                                                                      "Macrophage (SPP1+)",
                                                                                      "Fibroblast"))

Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1", # Epithelial 
                     "NKD1", "CTSC", "S100A6",
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "TAGLN", "", # myCAF
                     "HLA-DRB", "HLA-DRA", "HLA-DPA1", "HLA-DPB1", # apCAF
                     "VWF", "PECAM1", "MCAM", "LYVE1", "CCL21", "CLDN5", # Endothelial (Lymphatic)
                     "NAPSA", "MUC1", "CXCL17", # Alveolar cell
                     "ACTA2", "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", "SERPINA1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", "CXCL8", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "SPP1", "MMP9", "MMP12",
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN" # Plasma cell 
)

DotPlot(
  PM.obj_Macro,
  unique(unique(Canonical_genes)),
  assay = NULL,
  cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))

DimPlot(PM.obj_Macro, label = FALSE)




# Cell label transfer
PM.obj$Compartment <- Idents(PM.obj)
PM.obj_Macro$Compartment <- Idents(PM.obj_Macro)
for (i in levels(PM.obj_Macro$Compartment)){
  Cell_Labels <- names(PM.obj_Macro$Compartment[PM.obj_Macro$Compartment %in% i])
  PM.obj$Compartment <- as.character(PM.obj$Compartment)
  PM.obj$Compartment[names(PM.obj$Compartment) %in% Cell_Labels] <- i
  PM.obj$Compartment <- as.factor(PM.obj$Compartment)
}
# Set active identity as Compartment again
Idents(PM.obj) <- PM.obj$Compartment

DotPlot(PM.obj,
        unique(Canonical_genes),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))

DimPlot(PM.obj, label = FALSE)
DimPlot(PM.obj, label = TRUE)

levels(Idents(PM.obj))
Idents(object = PM.obj) <- factor(x = Idents(object = PM.obj), levels = c("Epithelial",
                                                                          "Epithelial (CEACAM6+)",
                                                                          "Epithelial (IGF2+)",
                                                                          "Epithelial (KRT5+)",
                                                                          "Epithelial (IRS2+)",
                                                                          "Epithelial (ELF3+)",
                                                                          "Epithelial (OLFM4+)",
                                                                          "Epithelial (NKD1+)",
                                                                          "Epithelial (CTSC+)",
                                                                          "Epithelial (S100A6+)",
                                                                          "Epithelial (Low quality)",
                                                                          "Fibroblast",
                                                                          "myCAF",
                                                                          "apCAF",
                                                                          "Endothelial",
                                                                          "Endothelial (Lymphatic)",
                                                                          "T cell",
                                                                          "Monocytes",
                                                                          "Macrophage",
                                                                          "Macrophage (SPP1+)",
                                                                          "Plasma cell",
                                                                          "Hepatocytes",
                                                                          "Alveolar cells",
                                                                          "Unknown"))
types_2 <- levels(Idents(object = PM.obj))
PM.obj$type <- Idents(object = PM.obj)


Canonical_genes <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1", # Epithelial 
                     "NKD1", "CTSC", "S100A6",
                     "COL3A1", "COL1A1", "SPARC", # Fibroblast 
                     "ACTA2", "TAGLN", "", # myCAF
                     "HLA-DRB", "HLA-DRA", "HLA-DPA1", "HLA-DPB1", # apCAF
                     "VWF", "PECAM1", "MCAM", "LYVE1", "CCL21", "CLDN5", # Endothelial (Lymphatic)
                     "CALD1", "CNN1", "CDH5", # Smooth muscle cell 
                     "CD3D", "CD3E", "IL32", "CD2", "IFITM1", # T cell 
                     "CD4", "IL7R", # CD4 
                     "CD8A", "CD8B", "CD2", "CD5", "CD7", "IL2RA", #(CD25) # CD8 
                     "CD79A", "CD79B", "MS4A1", "IGHM", # B cell 
                     "CD3D", "CD3G", "NCAM1", "IL7R", "FCGR3A", "KLRF1", "GZMB", "PRF1", "TYROBP", "CD244", # NK cell 
                     "LYZ", "S100A9", "S100A8", "CD14", "FCN1", # Myeloid lineage 
                     "CD14", #  (FCGR3A (CD16) negative : Classical, # Monocytes 
                     #               CD14 low, FCGR3A positive : Non-classical,
                     #               CD14 positive, FCGR3A positive : Intermediate)
                     "CXCL9", "HLA-DRB", "TNF", "IL6", "IL8", "IL1B", "CCL3", "IRF1", "IRF2", "IRF7", "CXCL8", # Monocytes 
                     "CD1C", "LYZ", "FCER1A", "CELC10A", # Dendritic cell 
                     "ITGAM", "FUT4", "CD40", "CD63", "LILRB1", "TREM1", "CXCL2", "APOE", # ITGAM(CD11b), FUT4(CD15), CD40, CD63, LILRB1(CD85), TREM1(CD354), CXCL2,  # Macrophage 
                     "SPP1", "MMP9", "MMP12",
                     "IGKC", "IGHG1/2", "IGKV4-1", "IGHA1", "JCHAIN", # Plasma cell 
                     "SERPINA1", "C3", "HP", "APOA1", "HPX", # Hepatocytes 
                     "NAPSA", "MUC1", "CXCL17" # Alveolar cell
)
DotPlot(PM.obj,
        unique(Canonical_genes),
        assay = NULL,
        cols = c("lightgrey", "red")
) + theme(axis.text.x = element_text(angle = 90))




# save & load
# saveRDS(PM.obj, file = "/Volumes/JY_Choi/202409_CosMX/20241123_PM_Seurat_obj_Annotation.rds")
# PM.obj <- readRDS("/Volumes/JY_Choi/202409_CosMX/20241123_PM_Seurat_obj_Annotation.rds")


# ..... Visualization ----
PM.obj@meta.data
n2 <- 40 # Higher amount of hex colors
hex_codes2 <- hue_pal()(n2) # Identify hex codes
show_col(hex_codes2)
color_code_19 <- c(
  "Epithelial" = "#91AA00",       
  "Epithelial (CEACAM6+)" = "#7CAE00",
  "Epithelial (IGF2+)" = "#61B200",
  "Epithelial (KRT5+)" = "#39B600",
  "Epithelial (IRS2+)" = "#00B92A",
  "Epithelial (ELF3+)" = "#00BB4E",
  "Epithelial (OLFM4+)" = "#00BE67",
  "Epithelial (NKD1+)" = "#00BF7D",
  "Epithelial (CTSC+)" = "#00C091",
  "Epithelial (S100A6+)" = "#00C1A3",
  "Epithelial (Low quality)" = "brown", # "#00C0B4",
  "Fibroblast" = "red",
  "Endothelial" = "#F8766D",
  "T cell" = "yellow",
  "Monocytes" = "orange",
  "Macrophage" = "pink",
  "Plasma cell" = "lightyellow",
  "Alveolar cells" = "blue",
  "Hepatocytes" = "#B385FF",
  "Unknown" = "darkgray")

levels(Idents(PM.obj))
ImageDimPlot(PM.obj, fov = "R6128_PM", axes = TRUE, cols = color_code_19) +
  coord_flip()
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "1"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "2"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "3"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "4"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "5"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "6"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "7"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "8"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "9"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "10"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "11"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "12"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "13"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
#ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "13", idents = c("Epithelial (Low quality)")),
#             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "14"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "15"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "16"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "17"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "18"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "19"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "20"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "21"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "22"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "23"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "24"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "25"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "26"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "27"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "28"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "29"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "30"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "31"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "32"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "33"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "34"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "35"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "36"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "37"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "38"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "39"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "40"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "41"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "42"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "43"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj, fov = "R6128_PM", cells = WhichCells(PM.obj, expression = fov == "44"),
             cols = color_code_19, size = 2, flip_xy = FALSE)


table(Idents(PM.obj))
table(Idents(PM.obj), PM.obj@meta.data$patients)
table(Idents(PM.obj), PM.obj@meta.data$tissue)
table(Idents(PM.obj), PM.obj@meta.data$fov)
Idents(PM.obj) <- PM.obj@meta.data$annotation

write.table(table(Idents(PM.obj), PM.obj@meta.data$fov), file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411122_PM_Seurat_annotation_fov.txt', 
            sep ='\t', quote = F,row.names = T)
PM.obj@meta.data$clinical <- paste0(PM.obj@meta.data$patients, "_", PM.obj@meta.data$tissue)
write.table(table(Idents(PM.obj), PM.obj@meta.data$clinical), file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/202411122_PM_Seurat_annotation_clinical.txt', 
            sep ='\t', quote = F,row.names = T)

# save & load
# saveRDS(PM.obj, file = "/Volumes/JY_Choi/202409_CosMX/20241122_PM_Seurat_obj_subset.rds")
# PM.obj <- readRDS("/Volumes/JY_Choi/202409_CosMX/20241122_PM_Seurat_obj_subset.rds")


# add patients number refer to fov
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(1,2)] <- 10
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(3,4)] <- 10
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(5,6)] <- 8
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(7,8)] <- 8
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(9)] <- 7
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(10,11)] <- 7
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(12,13)] <- 1
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(14)] <- 1
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(15,16)] <- 5
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(17,18)] <- 5
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(19,20)] <- 3
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(21,22)] <- 3
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(23,24)] <- 6
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(25,26)] <- 6
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(27,28)] <- 2
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(29,30)] <- 2
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(31,32)] <- 4
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(33,34)] <- 4
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(35,36)] <- 11
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(37,38)] <- 11
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(39,40)] <- 9
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(41,42)] <- 9
PM.obj@meta.data$patients[PM.obj@meta.data$fov %in% c(43,44)] <- 7
PM.obj@meta.data$patients %>% table()
#    1     2     3     4     5     6     7     8     9    10    11 
# 4129  9469  8463  8833  7766  8757 12866  9337 11731 12740 11533 


# add type information refer to patients
PM.obj@meta.data$type <- NULL
PM.obj@meta.data$type[PM.obj@meta.data$patients %in% c(1,2,3,7,8,9)] <- "synchronous"
PM.obj@meta.data$type[PM.obj@meta.data$patients %in% c(4,5,6,10,11)] <- "metachronous"
PM.obj@meta.data$type %>% table()
# metachronous  synchronous 
#        49629        55995 


# add tissue information refer to fov
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(1,2)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(3,4)] <- "lung"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(5,6)] <- "lung"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(7,8)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(9)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(10,11)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(12,13)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(14)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(15,16)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(17,18)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(19,20)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(21,22)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(23,24)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(25,26)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(27,28)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(29,30)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(31,32)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(33,34)] <- "liver"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(35,36)] <- "lung"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(37,38)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(39,40)] <- "colon"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(41,42)] <- "lung"
PM.obj@meta.data$tissue[PM.obj@meta.data$fov %in% c(43,44)] <- "lung"
PM.obj@meta.data$tissue %>% table()
# colon liver  lung 
# 45393 28506 31725 


# sanity check for clinical information
PM.obj@meta.data$clinical <- paste0(PM.obj@meta.data$fov, "_", PM.obj@meta.data$patients, "_", PM.obj@meta.data$type, "_", PM.obj@meta.data$tissue)
PM.obj@meta.data$clinical %>% table()
PM.obj@meta.data$annotation <- Idents(PM.obj)


# ... ...  ----



# Proportion plot ---- 
PM.obj <- readRDS("/Volumes/T7_JL_2T/Temp_JY_Choi/202409_CosMX/20241123_PM_Seurat_obj_Annotation.rds")
# change Epithelial cell annotations
# RenameIdents
new.PM.cluster.ids <- c("Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Fibroblast",
                        "Fibroblast",
                        "Fibroblast",
                        "Endothelial",
                        "Endothelial",
                        "T cell",
                        "Monocytes",
                        "Macrophage",
                        "Macrophage",
                        "Plasma cell",
                        "Hepatocytes",
                        "Alveolar cells",
                        "Low complexity",
                        "Unknown")
names(new.PM.cluster.ids) <- levels(PM.obj)
PM.obj <- RenameIdents(PM.obj, new.PM.cluster.ids)
Idents(PM.obj)
PM.obj@meta.data$annotation <- Idents(PM.obj)

PM.obj@meta.data$DEG_group <- paste0(PM.obj@meta.data$tissue, "_", PM.obj@meta.data$annotation)
PM.obj@meta.data$DEG_group
Idents(PM.obj) <- PM.obj@meta.data$DEG_group

table(Idents(PM.obj))


# ... ... colon_liver ----
# for comparison of colon vs liver
PM.obj_colon_liver <- subset(x = PM.obj, subset = fov %in% c(12:14, # patients 1
                                                             27:30, # patients 2
                                                             19:22, # patients 3
                                                             31:34, # patients 4
                                                             15:18, # patients 5
                                                             23:26, # patients 6
                                                             9:11 # # patients 7
))
PM.obj_colon_liver
# An object of class Seurat 
# 12390 features across 54529 samples within 2 assays 
Idents(PM.obj_colon_liver)
table(Idents(PM.obj_colon_liver))

table(Idents(PM.obj_colon_liver), PM.obj_colon_liver$orig.ident)
table(Idents(PM.obj_colon_liver), PM.obj_colon_liver$tissue)

# reorder Idents by alphabetical order using sort() function
Idents(PM.obj_colon_liver) <- factor(Idents(PM.obj_colon_liver), levels = sort(unique(PM.obj_colon_liver$DEG_group)))
table(Idents(PM.obj_colon_liver), PM.obj_colon_liver$orig.ident)

table(Idents(PM.obj_colon_liver), PM.obj_colon_liver$orig.ident)[1:10] # be careful that there is no colon_unknown cell 
table(Idents(PM.obj_colon_liver), PM.obj_colon_liver$orig.ident)[11:21]

sort(unique(new.PM.cluster.ids)) # for rownames

# make dat
dat_colon_liver <- data.frame(colon = c(table(Idents(PM.obj_colon_liver), PM.obj_colon_liver$orig.ident)[1:10], 0),
                              liver = table(Idents(PM.obj_colon_liver), PM.obj_colon_liver$orig.ident)[11:21])

dat_colon_liver
rownames(dat_colon_liver) <- sort(unique(new.PM.cluster.ids))


# Add an id variable for the filled regions and reshape
datm_colon_liver <- dat_colon_liver %>% 
  mutate(cell_type = factor(row_number())) %>%  
  gather(group, value, -cell_type)

datm_colon_liver$cell_type <- rownames(dat_colon_liver)

datm_colon_liver$cell_type <- factor(datm_colon_liver$cell_type, levels = unique(new.PM.cluster.ids))

ggplot(datm_colon_liver, aes(x = group, y = value, fill = cell_type)) +
  geom_bar(position = "fill",stat = "identity", colour="black") +
  # or:
  # geom_bar(position = position_fill(), stat = "identity") 
  scale_y_continuous(labels = scales::percent_format()) + 
  labs(y = "Cell percent ratio")
# scale_y_discrete(limits=c(rownames(dat)))

ggplot(datm_colon_liver, aes(x = group, y = value, fill = reorder(cell_type, desc(cell_type)))) +
  geom_bar(position = "fill",stat = "identity", colour="black") +
  # or:
  # geom_bar(position = position_fill(), stat = "identity") 
  scale_y_continuous(labels = scales::percent_format()) + 
  labs(y = "Cell percent ratio")
# scale_y_discrete(limits=c(rownames(dat)))



# ... ... colon_lung ----
# for comparison of colon vs lung
PM.obj_colon_lung <- subset(x = PM.obj, subset = fov %in% c(9,43:44, # # patients 7
                                                            5:8, # patients 8
                                                            39:42, # patients 9
                                                            1:4, # patients 10
                                                            35:38 # patients 11
))
PM.obj_colon_lung
# An object of class Seurat 
# 12390 features across 53370 samples within 2 assays 
Idents(PM.obj_colon_lung)
table(Idents(PM.obj_colon_lung))

table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)
table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$tissue)

# reorder Idents by alphabetical order using sort() function
Idents(PM.obj_colon_lung) <- factor(Idents(PM.obj_colon_lung), levels = sort(unique(PM.obj_colon_lung$DEG_group)))
table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)

table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)[1:9] # be careful that there is no colon_unknown cell and Hepatocytes
table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)[1:4]
table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)[5:9]
table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)[10:20]

sort(unique(new.PM.cluster.ids)) # for rownames

# make dat
dat_colon_lung <- data.frame(colon = c(table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)[1:4], 0, table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)[5:9], 0),
                             lung = table(Idents(PM.obj_colon_lung), PM.obj_colon_lung$orig.ident)[10:20])

dat_colon_lung
rownames(dat_colon_lung) <- sort(unique(new.PM.cluster.ids))


# Add an id variable for the filled regions and reshape
datm_colon_lung <- dat_colon_lung %>% 
  mutate(cell_type = factor(row_number())) %>%  
  gather(group, value, -cell_type)

datm_colon_lung$cell_type <- rownames(dat_colon_lung)

datm_colon_lung$cell_type <- factor(datm_colon_lung$cell_type, levels = unique(new.PM.cluster.ids))

ggplot(datm_colon_lung, aes(x = group, y = value, fill = cell_type)) +
  geom_bar(position = "fill",stat = "identity", colour="black") +
  # or:
  # geom_bar(position = position_fill(), stat = "identity") 
  scale_y_continuous(labels = scales::percent_format()) + 
  labs(y = "Cell percent ratio")
# scale_y_discrete(limits=c(rownames(dat)))

ggplot(datm_colon_lung, aes(x = group, y = value, fill = reorder(cell_type, desc(cell_type)))) +
  geom_bar(position = "fill",stat = "identity", colour="black") +
  # or:
  # geom_bar(position = position_fill(), stat = "identity") 
  scale_y_continuous(labels = scales::percent_format()) + 
  labs(y = "Cell percent ratio")
# scale_y_discrete(limits=c(rownames(dat)))














# ..... ..... ----
# DEG analysis ----
# Volcano plot JL ver
library(data.table) # Not necessary but super-useful
library(ggrepel)    # This is to avoid labels overalapping each other
library(ggplot2)

getwd()
setwd("/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/")

# change Epithelial cell annotations
# RenameIdents
new.PM.cluster.ids <- c("Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Epithelial",
                        "Fibroblast",
                        "myCAF",
                        "apCAF",
                        "Endothelial",
                        "Endothelial (Lymphatic)",
                        "T cell",
                        "Monocytes",
                        "Macrophage",
                        "Macrophage (SPP1+)",
                        "Plasma cell",
                        "Hepatocytes",
                        "Alveolar cells",
                        "Low complexity",
                        "Unknown")
names(new.PM.cluster.ids) <- levels(PM.obj)
PM.obj <- RenameIdents(PM.obj, new.PM.cluster.ids)
Idents(PM.obj)
PM.obj@meta.data$annotation <- Idents(PM.obj)

PM.obj@meta.data$DEG_group <- paste0(PM.obj@meta.data$tissue, "_", PM.obj@meta.data$annotation)
PM.obj@meta.data$DEG_group
Idents(PM.obj) <- PM.obj@meta.data$DEG_group




# ... 1) Colon vs Liver ----

# Subset seven patients colon & liver only
PM.obj_sub <- subset(x = PM.obj, subset = fov %in% c(12:14, # patients 1
                                                     27:30, # patients 2
                                                     19:22, # patients 3
                                                     31:34, # patients 4
                                                     15:18, # patients 5
                                                     23:26, # patients 6
                                                     9:11 # # patients 7
))
PM.obj_sub
# An object of class Seurat 
# 12390 features across 54529 samples within 2 assays 
Idents(PM.obj_sub)

# Find DE features between colon and liver
# 1) Epithelial
Epithelial.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_Epithelial", ident.2 = "colon_Epithelial")
# view results
head(Epithelial.de.markers,10)
write.table(Epithelial.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_Epithelial.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Epithelial.de.markers)

# Jitter p-values in volcano plot
# subsetting rows with p-value 0: 
pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# creating a random list of numbers around 1e-300. 
pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
pval_jitter <- 1*10^-pval_jitter 
# replace old p-values by new values 
pval_0$p_val_adj <- pval_jitter 
# creating a new data set for visualisation 
resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_Epithelial.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 2054
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 37 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 1807 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 5 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 1247 down-regulated genes


# 2) Fibroblast
Fibroblast.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_Fibroblast", ident.2 = "colon_Fibroblast")
# view results
head(Fibroblast.de.markers,10)
write.table(Fibroblast.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_Fibroblast.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Fibroblast.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_Fibroblast.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 712
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 92 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 683 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 7 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 29 down-regulated genes


# 3) myCAF
myCAF.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_myCAF", ident.2 = "colon_myCAF")
# view results
head(myCAF.de.markers,10)
write.table(myCAF.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_myCAF.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(myCAF.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_myCAF.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 5
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 1 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 1 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 4 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 4 down-regulated genes


# 4) apCAF
apCAF.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_apCAF", ident.2 = "colon_apCAF")
# view results
head(apCAF.de.markers,10)
write.table(apCAF.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_apCAF.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(apCAF.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_apCAF.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 14
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 7 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 8 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 4 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 6 down-regulated genes


# 5) T cell
Tcell.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_T cell", ident.2 = "colon_T cell")
# view results
head(Tcell.de.markers,10)
write.table(Tcell.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_T_cell.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Tcell.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_Tcell.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 40
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 17 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 22 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 8 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 18 down-regulated genes


# 6) Monocytes
Monocytes.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_Monocytes", ident.2 = "colon_Monocytes")
# view results
head(Monocytes.de.markers,10)
write.table(Monocytes.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_Monocytes.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Monocytes.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_Monocytes.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 0
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 0 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 0 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 0 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 0 down-regulated genes


# 7) Macrophage
Macrophage.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_Macrophage", ident.2 = "colon_Macrophage")
# view results
head(Macrophage.de.markers,10)
write.table(Macrophage.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_Macrophage.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Macrophage.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_MAcrophage.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 255
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 61 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 235 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 10 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 20 down-regulated genes


# 8) Macrophage (SPP1+)
Macrophage_SPP.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_Macrophage (SPP1+)", ident.2 = "colon_Macrophage (SPP1+)")
# view results
head(Macrophage_SPP.de.markers,10)
write.table(Macrophage_SPP.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_Macrophage_SPP1.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Macrophage_SPP.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_Monocytes.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 0
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 0 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 0 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 0 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 0 down-regulated genes


# 9) Plasma cell
Plasma.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "liver_Plasma cell", ident.2 = "colon_Plasma cell")
# view results
head(Plasma.de.markers,10)
write.table(Plasma.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20241123_PM_Seurat_Colon_Liver_DEGs_Plasma_cell.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Plasma.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20241123_Colon_Liver_DEGs_Plasma_cell.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 218
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 100 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 209 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 2 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 9 down-regulated genes




# ... 2) Colon vs Lung ----
# Subset five patients colon & lung only
PM.obj_sub <- subset(x = PM.obj, subset = fov %in% c(9,43:44, # # patients 7
                                                     5:8, # patients 8
                                                     39:42, # patients 9
                                                     1:4, # patients 10
                                                     35:38 # patients 11
                                                     
))
PM.obj_sub
# An object of class Seurat 
# 12390 features across 53370 samples within 2 assays 
Idents(PM.obj_sub)

# Find DE features between colon and lung
# 1) Epithelial
Epithelial.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_Epithelial", ident.2 = "colon_Epithelial")
# view results
head(Epithelial.de.markers,10)
write.table(Epithelial.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_Epithelial.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Epithelial.de.markers)

# Jitter p-values in volcano plot
# subsetting rows with p-value 0: 
pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# creating a random list of numbers around 1e-300. 
pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
pval_jitter <- 1*10^-pval_jitter 
# replace old p-values by new values 
pval_0$p_val_adj <- pval_jitter 
# creating a new data set for visualisation 
resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_Epithelial.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 1849
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 14 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 1645 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 7 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 204 down-regulated genes


# 2) Fibroblast
Fibroblast.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_Fibroblast", ident.2 = "colon_Fibroblast")
# view results
head(Fibroblast.de.markers,10)
write.table(Fibroblast.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_Fibroblast.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Fibroblast.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_Fibroblast.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 450
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 141 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 412 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 9 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 38 down-regulated genes


# 3) myCAF
myCAF.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_myCAF", ident.2 = "colon_myCAF")
# view results
head(myCAF.de.markers,10)
write.table(myCAF.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_myCAF.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(myCAF.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_myCAF.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 341
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 23 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 43 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 150 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 298 down-regulated genes


# 4) apCAF
apCAF.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_apCAF", ident.2 = "colon_apCAF")
# view results
head(apCAF.de.markers,10)
write.table(apCAF.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_apCAF.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(apCAF.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_apCAF.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 229
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 7 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 13 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 115 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 216 down-regulated genes


# 5) T cell
Tcell.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_T cell", ident.2 = "colon_T cell")
# view results
head(Tcell.de.markers,10)
write.table(Tcell.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_T_cell.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Tcell.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_Tcell.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 110
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 8 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 11 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 40 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 99 down-regulated genes


# 6) Monocytes
Monocytes.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_Monocytes", ident.2 = "colon_Monocytes")
# view results
head(Monocytes.de.markers,10)
write.table(Monocytes.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_Monocytes.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Monocytes.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_Monocytes.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 84
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 68 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 75 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 5 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 9 down-regulated genes


# 7) Macrophage
Macrophage.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_Macrophage", ident.2 = "colon_Macrophage")
# view results
head(Macrophage.de.markers,10)
write.table(Macrophage.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_Macrophage.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Macrophage.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_MAcrophage.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 142
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 26 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 84 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 15 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 58 down-regulated genes


# 8) Macrophage (SPP1+)
Macrophage_SPP.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_Macrophage (SPP1+)", ident.2 = "colon_Macrophage (SPP1+)")
# view results
head(Macrophage_SPP.de.markers,10)
write.table(Macrophage_SPP.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_Macrophage_SPP1.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Macrophage_SPP.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_Monocytes.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 4
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 1 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 3 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 1 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 1 down-regulated genes


# 9) Plasma cell
Plasma.de.markers <- FindMarkers(PM.obj_sub, ident.1 = "lung_Plasma cell", ident.2 = "colon_Plasma cell")
# view results
head(Plasma.de.markers,10)
write.table(Plasma.de.markers, file = '/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/DEG_analysis/output/20250115_PM_Seurat_Colon_Lung_DEGs_Plasma_cell.txt', 
            sep ='\t', quote = F,row.names = TRUE)

# Volcano plot
volcano_jl_input <- as.data.frame(Plasma.de.markers)

# # Jitter p-values in volcano plot
# # subsetting rows with p-value 0: 
# pval_0 <- subset(volcano_jl_input, volcano_jl_input$p_val_adj == 0) 
# # creating a random list of numbers around 1e-300. 
# pval_jitter <- round(rnorm(nrow(pval_0), mean =310, sd = 5),0) 
# pval_jitter <- 1*10^-pval_jitter 
# # replace old p-values by new values 
# pval_0$p_val_adj <- pval_jitter 
# # creating a new data set for visualisation 
# resA_1 <- subset(volcano_jl_input,volcano_jl_input$p_val_adj!=0) 
# volcano_jl_input <- rbind(resA_1, pval_0)

volcano_jl_input$log10padj <- -log(volcano_jl_input$p_val_adj,10)
volcano_jl_input$HUGOSymbol <- rownames(volcano_jl_input)
volcano_jl_input$colour <- NA
volcano_jl_input$colour <- as.factor(volcano_jl_input$colour)
volcano_jl_input$colour <- "red"
volcano_jl_input$colour <- c(ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC < -1 , "blue",
                                    ifelse(volcano_jl_input$p_val_adj < 0.05 & volcano_jl_input$avg_log2FC > 1, "red", NA)))
unique(volcano_jl_input$colour)
setDT(volcano_jl_input)

ggplot(data= volcano_jl_input, aes(x= avg_log2FC, y= log10padj, label= HUGOSymbol)) +
  geom_point(colour= 'grey90') +
  geom_point(data= volcano_jl_input[abs(avg_log2FC) > 2 & log10padj > 1], colour= 'grey70') +
  geom_point(colour= factor(volcano_jl_input$colour)) +
  geom_vline(xintercept= c(-1, 1), colour= 'blue', linetype= 'dashed') +
  geom_hline(yintercept= -log(0.05,10), colour= 'blue', linetype= 'dashed') +
  xlab('avg_log2FC') +
  ylab('-Log10 (padj)') +
  geom_text_repel(data = subset(volcano_jl_input, abs(volcano_jl_input$avg_log2FC) > 1 & p_val_adj < 0.05), 
                  aes(label = HUGOSymbol)) +
  theme_classic()
ggsave("output/DEG_volcanoplot/20250115_Colon_Lung_DEGs_Plasma_cell.tiff", device = "tiff", width = 5, heigh = 4, units = "in", dpi = 300)

# Gene list with padj < 0.05
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::select(c("HUGOSymbol", "avg_log2FC", "p_val_adj", "log10padj")) %>%
  nrow() # 104
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  nrow() # 27 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  nrow() # 71 up-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < -1) %>%
  nrow() # 7 down-regulated genes
volcano_jl_input %>% dplyr::filter(p_val_adj < 0.05) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  nrow() # 33 down-regulated genes












# ..... ..... ----
# DecoupleR ----
# https://saezlab.github.io/decoupleR/
library(decoupleR)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(pheatmap)
library(ggrepel)
# BiocManager::install("OmnipathR")


# ... For poster (colon vs liver CAF) ----

# prepare scRNA-seq data object
PM.obj <- readRDS("/Volumes/T7_JL_2T/Dropbox/project/JY_Choi/CosMX/20241123_PM_Seurat_obj_Annotation.rds")

# for comparison of colon vs liver for CAF cells
head(PM.obj@meta.data)

# CAF cells 
PM.obj_CAF <- subset(PM.obj, idents = c("Fibroblast",       
                                        "myCAF",
                                        "apCAF"))

PM.obj_CAF # 14833 cells
Idents(PM.obj_CAF)
head(PM.obj_CAF@meta.data)
PM.obj_CAF@meta.data$tissue %>% unique() # colon liver lung

# CAF cells in colon and liver only
PM.obj_CAF_colonliver <- subset(PM.obj_CAF, subset = tissue == c("colon",
                                                                 "liver"))

PM.obj_CAF_colonliver # 6264 cells
Idents(PM.obj_CAF_colonliver)
head(PM.obj_CAF_colonliver@meta.data)
PM.obj_CAF_colonliver@meta.data$tissue %>% unique() # colon liver 


Idents(PM.obj_CAF_colonliver) <- PM.obj_CAF_colonliver@meta.data$tissue

# We can observe that we have different cell types:
Seurat::DimPlot(PM.obj_CAF_colonliver, 
                reduction = "umap", 
                label = TRUE, 
                pt.size = 0.5) + 
  Seurat::NoLegend()
Seurat::DimPlot(PM.obj_CAF_colonliver, 
                reduction = "umap", 
                label = TRUE, split.by = "tissue",
                pt.size = 0.5) + 
  Seurat::NoLegend()


# ...... 1-1) Pathway activity inference from scRNA-seq ----
# PROGENy model

net <- decoupleR::get_progeny(organism = 'human', top = 500)
net


# Extract the normalized log-transformed counts
mat <- as.matrix(PM.obj_CAF_colonliver@assays$SCT@data)
mat[1:5,1:5]

# Run mlm
acts <- decoupleR::run_mlm(mat = mat,
                           net = net, 
                           .source = 'source', 
                           .target = 'target',
                           .mor = 'weight', 
                           minsize = 5)
acts

# Visualization
# From the obtained results, we will select the ulm activities and store them in our object as a new assay called pathwaysmlm:
# Extract mlm and store it in pathwaysmlm in data
PM.obj_CAF_colonliver[['pathwaysmlm']] <- acts %>%
  tidyr::pivot_wider(id_cols = 'source', 
                     names_from = 'condition',
                     values_from = 'score') %>%
  tibble::column_to_rownames(var = 'source') %>%
  Seurat::CreateAssayObject(.)

# Change assay
Seurat::DefaultAssay(object = PM.obj_CAF_colonliver) <- "pathwaysmlm"

# Scale the data
PM.obj_CAF_colonliver <- Seurat::ScaleData(PM.obj_CAF_colonliver)
PM.obj_CAF_colonliver@assays$pathwaysmlm@data <- PM.obj_CAF_colonliver@assays$pathwaysmlm@scale.data


# Exploration
# We can also see what is the mean activity per group across pathways:
# Extract activities from object as a long dataframe
df <- t(as.matrix(PM.obj_CAF_colonliver@assays$pathwaysmlm@data)) %>%
  as.data.frame() %>%
  dplyr::mutate(cluster = Seurat::Idents(PM.obj_CAF_colonliver)) %>%
  tidyr::pivot_longer(cols = -cluster, 
                      names_to = "source", 
                      values_to = "score") %>%
  dplyr::group_by(cluster, source) %>%
  dplyr::summarise(mean = mean(score))

# Transform to wide matrix
top_acts_mat <- df %>%
  tidyr::pivot_wider(id_cols = 'cluster', 
                     names_from = 'source',
                     values_from = 'mean') %>%
  tibble::column_to_rownames(var = 'cluster') %>%
  as.matrix()

# Color scale
colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu"))
colors.use <- grDevices::colorRampPalette(colors = colors)(100)

my_breaks <- c(seq(-1.25, 0, length.out = ceiling(100 / 2) + 1),
               seq(0.05, 1.25, length.out = floor(100 / 2)))

# Plot
pheatmap::pheatmap(mat = top_acts_mat,
                   color = colors.use,
                   border_color = "white",
                   breaks = my_breaks,
                   cellwidth = 20,
                   cellheight = 20,
                   treeheight_row = 20,
                   treeheight_col = 20)



# 
p1 <- Seurat::DimPlot(PM.obj_CAF_colonliver, 
                      reduction = "umap", 
                      label = TRUE, 
                      pt.size = 0.5) + 
  Seurat::NoLegend() + 
  ggplot2::ggtitle('Cell types')

colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu")[c(2, 10)])

p2 <- Seurat::FeaturePlot(PM.obj_CAF_colonliver, features = c("JAK-STAT")) + 
  ggplot2::scale_colour_gradient2(low = colors[1], mid = 'white', high = colors[2]) +
  ggplot2::ggtitle('JAK-STAT activity')

p <- p1 | p2
p




# ...... 1-2) Transcription factor activity inference from scRNA-seq ----
# PROGENy model

net <- decoupleR::get_collectri(organism = 'human',
                                split_complexes = FALSE)
net

library(data.table)


# Extract the normalized log-transformed counts
mat <- as.matrix(PM.obj_CAF_colonliver@assays$SCT@data)
mat[1:5,1:5]

# Run mlm
acts <- decoupleR::run_mlm(mat = mat,
                           net = net, 
                           .source = 'source', 
                           .target = 'target',
                           .mor = 'mor', 
                           minsize = 5)


# Alternatively, downsample to 15,000 cells
PM.obj_epi_downsample <- readRDS("/Volumes/T7_JL_2T/Dropbox/project/JY_Choi/CosMX/DecoupleR/20250401_PM.obj_epi_downsample_15000_tfsulm.rds")
PM.obj_epi_downsample

# Exploration
# We can also see what is the mean activity per group across pathways:
n_tfs <- 25

# Extract activities from object as a long dataframe
df <- t(as.matrix(PM.obj_epi_downsample@assays$tfsulm@data)) %>%
  as.data.frame() %>%
  dplyr::mutate(cluster = Seurat::Idents(PM.obj_epi_downsample)) %>%
  tidyr::pivot_longer(cols = -cluster, 
                      names_to = "source", 
                      values_to = "score") %>%
  dplyr::group_by(cluster, source) %>%
  dplyr::summarise(mean = mean(score))

# Get top tfs with more variable means across clusters
tfs <- df %>%
  dplyr::group_by(source) %>%
  dplyr::summarise(std = stats::sd(mean)) %>%
  dplyr::arrange(-abs(std)) %>%
  head(n_tfs) %>%
  dplyr::pull(source)

# Subset long data frame to top tfs and transform to wide matrix
top_acts_mat <- df %>%
  dplyr::filter(source %in% tfs) %>%
  tidyr::pivot_wider(id_cols = 'cluster', 
                     names_from = 'source',
                     values_from = 'mean') %>%
  tibble::column_to_rownames('cluster') %>%
  as.matrix()

# Color scale
colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu"))
colors.use <- grDevices::colorRampPalette(colors = colors)(100)

my_breaks <- c(seq(-2, 0, length.out = ceiling(100 / 2) + 1),
               seq(0.05, 2, length.out = floor(100 / 2)))

# Plot
pheatmap::pheatmap(mat = top_acts_mat,
                   color = colors.use,
                   border_color = "white",
                   breaks = my_breaks,
                   cellwidth = 15,
                   cellheight = 15,
                   treeheight_row = 20,
                   treeheight_col = 20) 



# 
p1 <- Seurat::DimPlot(PM.obj_epi, 
                      reduction = "umap", 
                      label = TRUE, 
                      pt.size = 0.5) + 
  Seurat::NoLegend() + 
  ggplot2::ggtitle('Cell types')

colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu")[c(2, 10)])

p2 <- Seurat::FeaturePlot(PM.obj_epi, features = c("JAK-STAT")) + 
  ggplot2::scale_colour_gradient2(low = colors[1], mid = 'white', high = colors[2]) +
  ggplot2::ggtitle('JAK-STAT activity')

p <- p1 | p2
p










# ..... ..... ----
# Cell chat ----
# Cell Chat tutorial
# https://htmlpreview.github.io/?https://github.com/jinworks/CellChat/blob/master/tutorial/CellChat-vignette.html

## Load the required libraries ---- 
# devtools::install_github("jinworks/CellChat")
# BiocManager::install("BiocNeighbors")
# install.packages('NMF')
# devtools::install_github("jokergoo/circlize")
library(CellChat)
library(patchwork)
setwd("/Volumes/T7_JL/Dropbox/project/JY_Choi/CosMX/")

options(stringsAsFactors = FALSE)
# reticulate::use_python("/Users/suoqinjin/anaconda3/bin/python", required=T) 


ptm = Sys.time()

## Start from a seurat object ----
# Subset patients3 colon (fov 19,20) ----
## Part I : Data input & processing and initialization of CellChat object ----
PM.obj_patient3_colon <- subset(x = PM.obj, subset = fov %in% c(19:20))
PM.obj_patient3_colon
ImageDimPlot(PM.obj_patient3_colon, fov = "R6128_PM", axes = TRUE) +
  coord_flip()

cellChat <- createCellChat(object = PM.obj_patient3_colon, group.by = "ident", assay = "SCT")
levels(cellChat@idents)
cellChat@idents <- factor(x = cellChat@idents, levels = c("colon_Epithelial",
                                                          "colon_Fibroblast",
                                                          "colon_myCAF",
                                                          "colon_apCAF",
                                                          "colon_Endothelial",
                                                          "colon_T cell",
                                                          "colon_Monocytes",
                                                          "colon_Macrophage",
                                                          "colon_Macrophage (SPP1+)",
                                                          "colon_Plasma cell",
                                                          "colon_Hepatocytes",
                                                          "colon_Low complexity"))

# Set the ligand-receptor interaction database
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data

# save tiff (paired)
tiff(file = "CellChat/output/patient3_colon/20241123_DatabaseCategory.tiff",
     width = 5, heigh = 3, units = "in", res = 400)
showDatabaseCategory(CellChatDB)
dev.off()

dplyr::glimpse(CellChatDB$interaction)

# use a subset of CellChatDB for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling
# set the used database in the object
cellChat@DB <- CellChatDB.use


# Preprocessing the expression data for cell-cell communication analysis
# subset the expression data of signaling genes for saving computation cost
cellChat <- subsetData(cellChat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) # do parallel
cellChat <- identifyOverExpressedGenes(cellChat)
cellChat <- identifyOverExpressedInteractions(cellChat)

execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> [1] 683.9092
# project gene expression data onto PPI (Optional: when running it, USER should set `raw.use = FALSE` in the function `computeCommunProb()` in order to use the projected data)
# cellchat <- projectData(cellchat, PPI.human)


## Part II: Inference of cell-cell communication network ----
# Compute the communication probability and infer cellular communication network
ptm = Sys.time()
cellChat <- computeCommunProb(cellChat, type = "triMean")
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2024-11-23 23:43:16.126299]"
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2024-11-23 23:44:30.689122]"
cellChat <- filterCommunication(cellChat, min.cells = 4)

# Extract the inferred cellular communication network as a data frame
df.net <- subsetCommunication(cellChat)
df.net$pathway_name %>% unique()
# "VEGF"       "MIF"        "SPP1"       "COMPLEMENT" "CypA"      


# Infer the cell-cell communication at a signaling pathway level
cellChat <- computeCommunProbPathway(cellChat)

# Calculate the aggregated cell-cell communication network
cellChat <- aggregateNet(cellChat)
execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> 482.0454

colon_color_code_12 = c("colon_Epithelial" = "#00BB4E",
                        "colon_Fibroblast" = "#FF0000",
                        "colon_myCAF" = "#CC0000",
                        "colon_apCAF" = "#990000",
                        "colon_Endothelial" = "#FF9900",
                        "colon_T cell" = "yellow",
                        "colon_Monocytes" = "#FFFF99",
                        "colon_Macrophage" = "#CC33CC",
                        "colon_Macrophage (SPP1+)" = "#FF00FF",
                        "colon_Plasma cell" = "lightyellow",
                        "colon_Hepatocytes" = "#B385FF",
                        "colon_Low complexity" = "#663333")
netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions",
                 color.use = colon_color_code_12)



ptm = Sys.time()
groupSize <- as.numeric(table(cellChat@idents))
par(mfrow = c(1,2), xpd=TRUE)
gg <- netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions",
                       color.use = colon_color_code_12)
gg <- netVisual_circle(cellChat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength",
                       color.use = colon_color_code_12)

# save tiff (paired)
tiff(file = "CellChat/output/patient3_colon/NetVisual_circle/20241123_NetVisual_circle_patient3_colon.tiff",
     width = 20, heigh = 10, units = "in", res = 200)
par(mfrow = c(1,2), xpd=TRUE)
gg <- netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions",
                       color.use = colon_color_code_12)
gg <- netVisual_circle(cellChat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength",
                       color.use = colon_color_code_12)
gg
dev.off()

# save tiff each
tiff(file = "CellChat/output/patient3_colon/NetVisual_circle/20241123_NetVisual_circle_patient3_colon_NO_interaction.tiff",
     width = 10, heigh = 10, units = "in", res = 200)
par(mfrow = c(1,1), xpd=TRUE)
netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions",
                 color.use = colon_color_code_12)
dev.off()
tiff(file = "CellChat/output/patient3_colon/NetVisual_circle/20241123_NetVisual_circle_patient3_colon_interaction_weights.tiff",
     width = 10, heigh = 10, units = "in", res = 200)
par(mfrow = c(1,1), xpd=TRUE)
netVisual_circle(cellChat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength",
                 color.use = colon_color_code_12)
dev.off()


# compare edge weights between differet networks
mat <- cellChat@net$weight
mat[1,]
par(mfrow = c(3,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

# save tiff (all 12 clusters)
tiff(file = "CellChat/output/patient3_colon/Edge_weights/20241123_Edge_weights_patient3_colon.tiff",
     width = 20, heigh = 15, units = "in", res = 200)
par(mfrow = c(3,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i],
                   color.use = colon_color_code_12)
}
dev.off()

# auto save each
getwd()
i <- 1
for (i in 1:nrow(mat)) {
  tiff(file = paste0("CellChat/output/patient3_colon/Edge_weights/20241123_Edge_weights_cluster12_", sprintf("%02d", i), "_", rownames(mat)[i], ".tiff"),
       width = 6, heigh = 6, units = "in", res = 200)
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i], 
                   vertex.label.cex = 0.8, margin = 0,
                   color.use = colon_color_code_12)
  dev.off()
}





## Part III: Visualization of cell-cell communication network ----

# Visualize each signaling pathway using Hierarchy plot, Circle plot or Chord diagram
pathways.show <- c("SPP1") # "VEGF"       "MIF"        "SPP1"       "COMPLEMENT" "CypA"      
# Hierarchy plot
# Here we define `vertex.receive` so that the left portion of the hierarchy plot shows signaling to fibroblast and the right portion shows signaling to immune cells 
vertex.receiver = seq(1,4) # a numeric vector. 
netVisual_aggregate(cellChat, signaling = pathways.show,  vertex.receiver = vertex.receiver)
# Circle plot
par(mfrow=c(1,1))
netVisual_aggregate(cellChat, signaling = pathways.show, layout = "circle",
                    color.use = colon_color_code_12)
dev.off()

# Chord diagram
par(mfrow=c(2,2))
netVisual_aggregate(cellChat, signaling = pathways.show, layout = "chord")
# Error: not enough space for cells at track index '1'.

pdf(file = "CellChat/output/patient3_colon/NetVisual_aggregate/20241123_NetVisual_aggregate_patient3_colon_cluster12.pdf", width = 20, height =16)
netVisual_aggregate(cellChat, signaling = pathways.show, layout = "chord", margin = -2,
                    color.use = colon_color_code_12)
dev.off()

# save each
pathways.show <- df.net$pathway_name %>% unique()
for (i in 1:length(pathways.show)) {
  pdf(file = paste0("CellChat/output/patient3_colon/NetVisual_aggregate/20241123_NetVisual_aggregate_patient3_colon_cluster12_", sprintf("%02d", i), "_", pathways.show[i], ".pdf"),
      width = 8, heigh = 8)
  netVisual_aggregate(cellChat, signaling = pathways.show[i], layout = "chord",
                      color.use = colon_color_code_12)
  dev.off()
}


# Heatmap
pathways.show <- c("SPP1")
par(mfrow=c(1,1))
pdf(file = paste0("CellChat/output/patient3_colon/Heatmap/20241123_Heatmap_patient3_colon_cluster12_01_SPP1", ".pdf"),
    width = 8, heigh = 6)
netVisual_heatmap(cellChat, signaling = pathways.show, color.heatmap = "Reds")
#> Do heatmap based on a single object
dev.off()

# save each
pathways.show <- df.net$pathway_name %>% unique()
par(mfrow=c(1,1))
i = 5
repeat{
  pdf(file = paste0("CellChat/output/patient3_colon/Heatmap/20241123_Heatmap_patient3_colon_cluster12_", sprintf("%02d", i), "_", pathways.show[i], ".pdf"),
      width = 8, heigh = 6)
  netVisual_heatmap(cellChat, signaling = pathways.show[i], color.heatmap = "Reds")
  dev.off()
  if(i>=length(pathways.show)) break
  i = i + 1
}


# Chord diagram
group.cellType <- c("Fibroblast", "Epithelial", "Endothelial", rep("Immune", 2), "Fibroblast", "Low complexity", 
                    rep("Immune", 2), "Fibroblast", "Immune", "Hepatocytes") # grouping cell clusters into Epithelial, stomal and immune cells
names(group.cellType) <- levels(cellChat@idents)
pathways.show <- c("SPP1")
netVisual_chord_cell(cellChat, signaling = pathways.show, group = group.cellType, title.name = paste0(pathways.show, " signaling network"),
                     color.use = color_code_12)
#> Plot the aggregated cell-cell communication network at the signaling pathway level

pdf(file = paste0("CellChat/output/patient3_colon/NetVisual_chord/20241123_NetVisual_chord", ".pdf"), width = 15, height =16)
netVisual_chord_cell(cellChat, signaling = pathways.show, group = group.cellType, title.name = paste0(pathways.show, " signaling network"),
                     color.use = color_code_12)
dev.off()

# save each
pathways.show <- df.net$pathway_name %>% unique()
for (i in 1:length(pathways.show)) {
  pdf(file = paste0("CellChat/output/patient3_colon/NetVisual_chord/20241123_NetVisual_chord_patient3_colon_cluster12_", sprintf("%02d", i), "_", pathways.show[i], ".pdf"),
      width = 8, heigh = )
  netVisual_chord_cell(cellChat, signaling = pathways.show[i], group = group.cellType, title.name = paste0(pathways.show[i], " signaling network"),
                       color.use = color_code_12)
  dev.off()
}



# Compute the contribution of each ligand-receptor pair to the overall signaling pathway and visualize cell-cell communication mediated by a single ligand-receptor pair
pathways.show <- df.net$pathway_name %>% unique()
pdf(file = paste0("CellChat/output/patient3_colon/NetAnalysis_contribution/20241123_NetAnalysis_contribution_patient3_colon_cluster12", ".pdf"), width = 5, height =3)
netAnalysis_contribution(cellChat, signaling = pathways.show)
dev.off()

CONTRIB <- netAnalysis_contribution(cellChat, signaling = pathways.show, thresh = 0.05, return.data = T, font.size = 12)
CONTRIB$LR.contribution$name <- factor(CONTRIB$LR.contribution$name, levels = CONTRIB$LR.contribution$name[order(CONTRIB$LR.contribution$contribution)])


pathways.show <- c("SPP1")
pairLR.CXCL <- extractEnrichedLR(cellChat, signaling = pathways.show, geneLR.return = FALSE)
LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,4) # a numeric vector
netVisual_individual(cellChat, signaling = pathways.show, pairLR.use = LR.show, vertex.receiver = vertex.receiver)
#> [[1]]
# Circle plot
netVisual_individual(cellChat, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")

# save each
pathways.show <- df.net$pathway_name %>% unique()
i = 1
repeat{
  pairLR.CXCL <- extractEnrichedLR(cellChat, signaling = pathways.show[i], geneLR.return = FALSE)
  j = 1
  repeat{
    LR.show <- pairLR.CXCL[j,]
    pdf(file = paste0("CellChat/output/patient3_colon/NetVisual_individual/20241123_NetVisual_individual_patient3_colon_cluster12_", sprintf("%02d", i), "_", pathways.show[i], "_", LR.show, ".pdf"),
        width = 8, heigh = 8)
    netVisual_individual(cellChat, signaling = pathways.show[i], pairLR.use = LR.show, vertex.receiver = vertex.receiver,
                         color.use = color_code_12)
    dev.off()
    if(j>=nrow(pairLR.CXCL)) break
    j = j + 1}
  if(i>=length(pathways.show)) break
  i = i + 1}


# Chord diagram
netVisual_individual(cellChat, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
# Error: not enough space for cells at track index '1'.

pdf(file ="CellChat/output/patient3_colon/NetVisual_individual/20241123_NetVisual_individual_patient3_colon_cluster12_01.pdf", width = 15, height =15)
netVisual_individual(cellChat, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
dev.off()

# save each
pathways.show <- df.net$pathway_name %>% unique()
i = 1
repeat{
  pairLR.CXCL <- extractEnrichedLR(cellChat, signaling = pathways.show[i], geneLR.return = FALSE)
  j = 1
  repeat{
    LR.show <- pairLR.CXCL[j,]
    pdf(file = paste0("CellChat/output/patient3_colon/NetVisual_individual/20241123_NetVisual_individual_patient3_colon_cluster12_chord_", sprintf("%02d", i), "_", pathways.show[i], "_", LR.show, ".pdf"),
        width = 8, heigh = 8)
    netVisual_individual(cellChat, signaling = pathways.show[i], pairLR.use = LR.show, layout = "chord",
                         color.use = color_code_12)
    dev.off()
    if(j>=nrow(pairLR.CXCL)) break
    j = j + 1}
  if(i>=length(pathways.show)) break
  i = i + 1}





# Automatically save the plots of the all inferred network for quick exploration

# Access all the signaling pathways showing significant communications
pathways.show.all <- cellChat@netP$pathways
# check the order of cell identity to set suitable vertex.receiver
levels(cellChat@idents)
vertex.receiver = seq(1,4)
for (i in 1:length(pathways.show.all)) {
  # Visualize communication network associated with both signaling pathway and individual L-R pairs
  netVisual(cellChat, signaling = pathways.show.all[i], vertex.receiver = vertex.receiver, layout = "hierarchy")
  # Compute and visualize the contribution of each ligand-receptor pair to the overall signaling pathway
  gg <- netAnalysis_contribution(cellChat, signaling = pathways.show.all[i])
  ggsave(filename = paste0("CellChat/output/patient3_colon/NetAnalysis_contribution/20241123_NetAnalysis_contribution_patient3_colon_cluster12_", sprintf("%02d", i), "_", pathways.show.all[i], "_L-R_contribution.pdf"), plot=gg, width = 3, height = 2, units = 'in', dpi = 300)
}



# Visualize cell-cell communication mediated by multiple ligand-receptors or signaling pathways
# Bubble plot
# show all the significant interactions (L-R pairs) from some cell groups (defined by 'sources.use') to other cell groups (defined by 'targets.use')
pdf(file ="CellChat/output/patient3_colon/NetVisual_bubble/20241123_NetVisual_individual_patient3_colon_cluster12_01.pdf", width = 7, height = 6)
netVisual_bubble(cellChat, sources.use = 1, targets.use = c(1:12), remove.isolate = FALSE)
#> Comparing communications on a single object
dev.off()



# save each
i = 1
repeat{
  pdf(file = paste0("CellChat/output/patient3_colon/NetVisual_bubble/20241123_NetVisual_bubble_patient3_colon_cluster12_", sprintf("%02d", i), "_", levels(cellChat@idents)[i], ".pdf"),
      width = 7, heigh = 6)
  netVisual_bubble(cellChat, sources.use = i, targets.use = c(1:12), remove.isolate = FALSE)
  dev.off()
  if(i>=length(levels(cellChat@idents))) break
  i = i + 1
}



# show all the significant interactions (L-R pairs) associated with certain signaling pathways
netVisual_bubble(cellChat, sources.use = 11, targets.use = c(1:12), signaling = pathways.show.all, remove.isolate = FALSE)
#> Comparing communications on a single object

# show all the significant interactions (L-R pairs) based on user's input (defined by `pairLR.use`)
pairLR.use <- extractEnrichedLR(cellChat, signaling = pathways.show.all)
netVisual_bubble(cellChat, sources.use = c(10,11), targets.use = c(1:3,12), pairLR.use = pairLR.use, remove.isolate = TRUE)
#> Comparing communications on a single object

# Chord diagram
# show all the significant interactions (L-R pairs) from some cell groups (defined by 'sources.use') to other cell groups (defined by 'targets.use')
# show all the interactions sending from Inflam.FIB
netVisual_chord_gene(cellChat, sources.use = 11, targets.use = c(1:5), lab.cex = 0.5,legend.pos.y = 30)

# show all the interactions received by Inflam.DC
netVisual_chord_gene(cellChat, sources.use = c(1,2,3,4), targets.use = 8, legend.pos.x = 15)



# Plot the signaling gene expression distribution using violin/dot plot

plotGeneExpression(cellChat, signaling = "SPP1",
                   color.use = color_code_12)

# save each
pathways.show.all <- cellChat@netP$pathways
i = 1
repeat{
  pdf(file = paste0("CellChat/output/patient3_colon/plotGeneExpression/20241123_plotGeneExpression_patient3_colon_cluster12_", sprintf("%02d", i), "_", pathways.show.all[i], ".pdf"),
      width = 12, heigh = 6)
  plotGeneExpression(cellChat, signaling = pathways.show.all[i],
                     color.use = color_code_12)
  dev.off()
  if(i>=length(pathways.show.all)) break
  i = i + 1
}




## Part IV: Systems analysis of cell-cell communication network ----
# Identify signaling roles (e.g., dominant senders, receivers) of cell groups as well as the major contributing signaling
# Compute and visualize the network centrality scores
ptm = Sys.time()
# Compute the network centrality scores
cellChat <- netAnalysis_computeCentrality(cellChat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
pathways.show <- c("SPP1")
netAnalysis_signalingRole_network(cellChat, signaling = pathways.show, width = 12, height = 2.5, font.size = 10,
                                  color.use = color_code_12)

# save each
pathways.show <- df.net$pathway_name %>% unique()
for (i in 1:length(pathways.show)) {
  pdf(file = paste0("CellChat/output/patient3_colon/NetAnalysis_signalingRole_network/20241123_NetAnalysis_signalingRole_netwrok_patient3_colon_cluster12_", sprintf("%02d", i), "_", pathways.show[i], ".pdf"),
      width = 6, heigh = 3.4)
  netAnalysis_signalingRole_network(cellChat, signaling = pathways.show[i], width = 12, height = 2.5, font.size = 10,
                                    color.use = color_code_12)
  dev.off()
}


# Visualize the dominant senders (sources) and receivers (targets) in a 2D space
# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
gg1 <- netAnalysis_signalingRole_scatter(cellChat)
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
# Signaling role analysis on the cell-cell communication networks of interest
gg2 <- netAnalysis_signalingRole_scatter(cellChat, signaling = pathways.show)
#> Signaling role analysis on the cell-cell communication network from user's input
gg1 + gg2
dev.off()

# Identify signals contributing most to outgoing or incoming signaling of certain cell groups
# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
ht1 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "outgoing", width = 12, height = 6, font.size = 10,
                                         color.use = color_code_12)
ht2 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "incoming", width = 12, height = 6, font.size = 10,
                                         color.use = color_code_12)
ht1 + ht2

# save
pathways.show <- df.net$pathway_name %>% unique()
pdf(file = paste0("CellChat/output/patient3_colon/NetAnalysis_signalingRole_heatmap/20241123_NetAnalysis_signalingRole_heatmap_patient3_colon_cluster12", ".pdf"),
    width = 9, heigh = 5)
par(mfrow = c(1,1), xpd=TRUE)
ht1 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "outgoing", width = 8, height = 2.5, font.size = 10,
                                         color.use = color_code_12)
ht2 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "incoming", width = 8, height = 2.5, font.size = 10,
                                         color.use = color_code_12)
gg <- ht1 + ht2
gg
dev.off()




# Signaling role analysis on the cell-cell communication networks of interest
ht <- netAnalysis_signalingRole_heatmap(cellChat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)
ht




# Identify global communication patterns to explore how multiple cell types and signaling pathways coordinate together
# Identify and visualize outgoing communication pattern of secreting cells





# Manifold and classification learning analysis of signaling networks
# Identify signaling groups based on their functional similarity
cellChat <- computeNetSimilarity(cellChat, type = "functional")
cellChat <- netEmbedding(cellChat, type = "functional")
#> Manifold learning of the signaling networks for a single dataset
cellChat <- netClustering(cellChat, type = "functional")
#> Classification learning of the signaling networks for a single dataset
# Visualization in 2D-space
netVisual_embedding(cellChat, type = "functional", label.size = 3.5)


# Identify signaling groups based on structure similarity
cellChat <- computeNetSimilarity(cellChat, type = "structural")
cellChat <- netEmbedding(cellChat, type = "structural")
#> Manifold learning of the signaling networks for a single dataset
cellChat <- netClustering(cellChat, type = "structural")
#> Classification learning of the signaling networks for a single dataset
# Visualization in 2D-space
netVisual_embedding(cellChat, type = "structural", label.size = 3.5)



execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> [1] 166.2678





# Subset patients3 liver (fov 21,22) ----
## Part I : Data input & processing and initialization of CellChat object ----
PM.obj_patient3_liver <- subset(x = PM.obj, subset = fov %in% c(21:22))
PM.obj_patient3_liver
ImageDimPlot(PM.obj_patient3_liver, fov = "R6128_PM", axes = TRUE) +
  coord_flip()

cellChat <- createCellChat(object = PM.obj_patient3_liver, group.by = "ident", assay = "SCT")
levels(cellChat@idents)
cellChat@idents <- factor(x = cellChat@idents, levels = c("liver_Epithelial",
                                                          "liver_Fibroblast",
                                                          "liver_apCAF",
                                                          "liver_Endothelial",
                                                          "liver_T cell",
                                                          "liver_Monocytes",
                                                          "liver_Macrophage",
                                                          "liver_Macrophage (SPP1+)",
                                                          "liver_Plasma cell",
                                                          "liver_Hepatocytes",
                                                          "liver_Low complexity"))

# Set the ligand-receptor interaction database
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data

# save tiff (paired)
tiff(file = "CellChat/output/patient3_liver/20241123_DatabaseCategory.tiff",
     width = 5, heigh = 3, units = "in", res = 400)
showDatabaseCategory(CellChatDB)
dev.off()

dplyr::glimpse(CellChatDB$interaction)

# use a subset of CellChatDB for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling
# set the used database in the object
cellChat@DB <- CellChatDB.use


# Preprocessing the expression data for cell-cell communication analysis
# subset the expression data of signaling genes for saving computation cost
cellChat <- subsetData(cellChat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) # do parallel
cellChat <- identifyOverExpressedGenes(cellChat)
cellChat <- identifyOverExpressedInteractions(cellChat)

execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> [1] 65301.53
# project gene expression data onto PPI (Optional: when running it, USER should set `raw.use = FALSE` in the function `computeCommunProb()` in order to use the projected data)
# cellchat <- projectData(cellchat, PPI.human)


## Part II: Inference of cell-cell communication network ----
# Compute the communication probability and infer cellular communication network
ptm = Sys.time()
cellChat <- computeCommunProb(cellChat, type = "triMean")
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2024-11-24 18:47:45.61843]"
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2024-11-24 18:48:53.843738]"
cellChat <- filterCommunication(cellChat, min.cells = 4)

# Extract the inferred cellular communication network as a data frame
df.net <- subsetCommunication(cellChat)
df.net$pathway_name %>% unique()
# "VEGF"       "CXCL"       "MIF"        "LIGHT"      "TWEAK"      "SPP1"       "COMPLEMENT" "GALECTIN"   "CypA"       "PLAU" 


# Infer the cell-cell communication at a signaling pathway level
cellChat <- computeCommunProbPathway(cellChat)

# Calculate the aggregated cell-cell communication network
cellChat <- aggregateNet(cellChat)
execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> 891.8596

liver_color_code_12 = c("liver_Epithelial" = "#00BB4E",
                        "liver_Fibroblast" = "#FF0000",
                        # "liver_myCAF" = "#CC0000",
                        "liver_apCAF" = "#990000",
                        "liver_Endothelial" = "#FF9900",
                        "liver_T cell" = "yellow",
                        "liver_Monocytes" = "#FFFF99",
                        "liver_Macrophage" = "#CC33CC",
                        "liver_Macrophage (SPP1+)" = "#FF00FF",
                        "liver_Plasma cell" = "lightyellow",
                        "liver_Hepatocytes" = "#B385FF",
                        "liver_Low complexity" = "#663333")
netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions",
                 color.use = liver_color_code_12)

ptm = Sys.time()
groupSize <- as.numeric(table(cellChat@idents))
par(mfrow = c(1,2), xpd=TRUE)
gg <- netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions",
                       color.use = liver_color_code_12)
gg <- netVisual_circle(cellChat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength",
                       color.use = liver_color_code_12)

# save tiff (paired)
tiff(file = "CellChat/output/patient3_liver/NetVisual_circle/20241123_NetVisual_circle_patient3_liver.tiff",
     width = 20, heigh = 10, units = "in", res = 200)
par(mfrow = c(1,2), xpd=TRUE)
gg <- netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions",
                       color.use = liver_color_code_12)
gg <- netVisual_circle(cellChat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength",
                       color.use = liver_color_code_12)
gg
dev.off()

# save tiff each
tiff(file = "CellChat/output/patient3_liver/NetVisual_circle/20241123_NetVisual_circle_patient3_liver_NO_interaction.tiff",
     width = 10, heigh = 10, units = "in", res = 200)
par(mfrow = c(1,1), xpd=TRUE)
netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions",
                 color.use = liver_color_code_12)
dev.off()
tiff(file = "CellChat/output/patient3_liver/NetVisual_circle/20241123_NetVisual_circle_patient3_liver_interaction_weights.tiff",
     width = 10, heigh = 10, units = "in", res = 200)
par(mfrow = c(1,1), xpd=TRUE)
netVisual_circle(cellChat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength",
                 color.use = liver_color_code_12)
dev.off()


# compare edge weights between differet networks
mat <- cellChat@net$weight
mat[1,]
par(mfrow = c(3,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i],
                   color.use = liver_color_code_12)
}

# save tiff (all 12 clusters)
tiff(file = "CellChat/output/patient3_liver/Edge_weights/20241123_Edge_weights_patient3_liver.tiff",
     width = 20, heigh = 15, units = "in", res = 200)
par(mfrow = c(3,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i],
                   color.use = liver_color_code_12)
}
dev.off()

# auto save each
getwd()
i <- 1
for (i in 1:nrow(mat)) {
  tiff(file = paste0("CellChat/output/patient3_liver/Edge_weights/20241123_Edge_weights_cluster12_", sprintf("%02d", i), "_", rownames(mat)[i], ".tiff"),
       width = 6, heigh = 6, units = "in", res = 200)
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i], 
                   vertex.label.cex = 0.8, margin = 0,
                   color.use = liver_color_code_12)
  dev.off()
}





## Part III: Visualization of cell-cell communication network ----

# Visualize each signaling pathway using Hierarchy plot, Circle plot or Chord diagram
pathways.show <- c("SPP1") # "VEGF"       "CXCL"       "MIF"        "LIGHT"      "TWEAK"      "SPP1"       "COMPLEMENT" "GALECTIN"   "CypA"       "PLAU"
# Hierarchy plot
# Here we define `vertex.receive` so that the left portion of the hierarchy plot shows signaling to fibroblast and the right portion shows signaling to immune cells 
vertex.receiver = seq(1,4) # a numeric vector. 
netVisual_aggregate(cellChat, signaling = pathways.show,  vertex.receiver = vertex.receiver)
# Circle plot
par(mfrow=c(1,1))
netVisual_aggregate(cellChat, signaling = pathways.show, layout = "circle")
dev.off()

# Chord diagram
par(mfrow=c(2,2))
netVisual_aggregate(cellChat, signaling = pathways.show, layout = "chord")
# Error: not enough space for cells at track index '1'.

pdf(file = "CellChat/output/patient3_liver/NetVisual_aggregate/20241123_NetVisual_aggregate_patient3_liver_cluster12.pdf", width = 20, height =16)
netVisual_aggregate(cellChat, signaling = pathways.show, layout = "chord", margin = -2,
                    color.use = liver_color_code_12)
dev.off()

# save each
pathways.show <- df.net$pathway_name %>% unique()
for (i in 1:length(pathways.show)) {
  pdf(file = paste0("CellChat/output/patient3_liver/NetVisual_aggregate/20241123_NetVisual_aggregate_patient3_liver_cluster12_", sprintf("%02d", i), "_", pathways.show[i], ".pdf"),
      width = 8, heigh = 8)
  netVisual_aggregate(cellChat, signaling = pathways.show[i], layout = "chord",
                      color.use = liver_color_code_12)
  dev.off()
}


# Heatmap
pathways.show <- c("SPP1")
par(mfrow=c(1,1))
pdf(file = paste0("CellChat/output/patient3_liver/Heatmap/20241123_Heatmap_patient3_liver_cluster12_01_SPP1", ".pdf"),
    width = 8, heigh = 6)
netVisual_heatmap(cellChat, signaling = pathways.show, color.heatmap = "Reds",
                  color.use = liver_color_code_12)
netVisual_heatmap(cellChat, signaling = pathways.show,
                  color.use = liver_color_code_12)
#> Do heatmap based on a single object
dev.off()

# save each
pathways.show <- df.net$pathway_name %>% unique()
par(mfrow=c(1,1))
i = 1
repeat{
  pdf(file = paste0("CellChat/output/patient3_liver/Heatmap/20241123_Heatmap_patient3_liver_cluster12_", sprintf("%02d", i), "_", pathways.show[i], ".pdf"),
      width = 8, heigh = 6)
  netVisual_heatmap(cellChat, signaling = pathways.show[i], color.heatmap = "Reds",
                    color.use = liver_color_code_12)
  dev.off()
  if(i>=length(pathways.show)) break
  i = i + 1
}


# Chord diagram
group.cellType <- c("Epithelial", "Immune", "Hepatocytes", "Fibroblast", "Fibroblast",
                    "Low complexity", "Immune", "Endothelial", "Immune", "Immune", "Immune") # grouping cell clusters into Epithelial, stomal and immune cells
names(group.cellType) <- levels(cellChat@idents)
pathways.show <- c("SPP1")
netVisual_chord_cell(cellChat, signaling = pathways.show, group = group.cellType, title.name = paste0(pathways.show, " signaling network"),
                     color.use = liver_color_code_12)
#> Plot the aggregated cell-cell communication network at the signaling pathway level

pdf(file = paste0("CellChat/output/patient3_liver/NetVisual_chord/20241123_NetVisual_chord", ".pdf"), width = 15, height =16)
netVisual_chord_cell(cellChat, signaling = pathways.show, group = group.cellType, title.name = paste0(pathways.show, " signaling network"),
                     color.use = liver_color_code_12)
dev.off()

# save each
pathways.show <- df.net$pathway_name %>% unique()
for (i in 1:length(pathways.show)) {
  pdf(file = paste0("CellChat/output/patient3_liver/NetVisual_chord/20241123_NetVisual_chord_patient3_liver_cluster12_", sprintf("%02d", i), "_", pathways.show[i], ".pdf"),
      width = 8, heigh = )
  netVisual_chord_cell(cellChat, signaling = pathways.show[i], group = group.cellType, title.name = paste0(pathways.show[i], " signaling network"),
                       color.use = liver_color_code_12)
  dev.off()
}



# Compute the contribution of each ligand-receptor pair to the overall signaling pathway and visualize cell-cell communication mediated by a single ligand-receptor pair
pathways.show <- df.net$pathway_name %>% unique()
pdf(file = paste0("CellChat/output/patient3_liver/NetAnalysis_contribution/20241123_NetAnalysis_contribution_patient3_liver_cluster12", ".pdf"), width = 5, height =3)
netAnalysis_contribution(cellChat, signaling = pathways.show)
dev.off()

CONTRIB <- netAnalysis_contribution(cellChat, signaling = pathways.show, thresh = 0.05, return.data = T, font.size = 12)
CONTRIB$LR.contribution$name <- factor(CONTRIB$LR.contribution$name, levels = CONTRIB$LR.contribution$name[order(CONTRIB$LR.contribution$contribution)])


pathways.show <- c("SPP1")
pairLR.CXCL <- extractEnrichedLR(cellChat, signaling = pathways.show, geneLR.return = FALSE)
LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,4) # a numeric vector
netVisual_individual(cellChat, signaling = pathways.show, pairLR.use = LR.show, vertex.receiver = vertex.receiver)
#> [[1]]
# Circle plot
netVisual_individual(cellChat, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")

# save each
pathways.show <- df.net$pathway_name %>% unique()
i = 1
repeat{
  pairLR.CXCL <- extractEnrichedLR(cellChat, signaling = pathways.show[i], geneLR.return = FALSE)
  j = 1
  repeat{
    LR.show <- pairLR.CXCL[j,]
    pdf(file = paste0("CellChat/output/patient3_liver/NetVisual_individual/20241123_NetVisual_individual_patient3_liver_cluster12_", sprintf("%02d", i), "_", pathways.show[i], "_", LR.show, ".pdf"),
        width = 8, heigh = 8)
    netVisual_individual(cellChat, signaling = pathways.show[i], pairLR.use = LR.show, vertex.receiver = vertex.receiver,
                         color.use = liver_color_code_12)
    dev.off()
    if(j>=nrow(pairLR.CXCL)) break
    j = j + 1}
  if(i>=length(pathways.show)) break
  i = i + 1}


# Chord diagram
netVisual_individual(cellChat, signaling = pathways.show, pairLR.use = LR.show, layout = "chord",
                     color.use = liver_color_code_12)
# Error: not enough space for cells at track index '1'.

pdf(file ="CellChat/output/patient3_liver/NetVisual_individual/20241123_NetVisual_individual_patient3_liver_cluster12_01.pdf", width = 15, height =15)
netVisual_individual(cellChat, signaling = pathways.show, pairLR.use = LR.show, layout = "chord",
                     color.use = liver_color_code_12)
dev.off()

# save each
pathways.show <- df.net$pathway_name %>% unique()
i = 1
repeat{
  pairLR.CXCL <- extractEnrichedLR(cellChat, signaling = pathways.show[i], geneLR.return = FALSE)
  j = 1
  repeat{
    LR.show <- pairLR.CXCL[j,]
    pdf(file = paste0("CellChat/output/patient3_liver/NetVisual_individual/20241123_NetVisual_individual_patient3_liver_cluster12_chord_", sprintf("%02d", i), "_", pathways.show[i], "_", LR.show, ".pdf"),
        width = 8, heigh = 8)
    netVisual_individual(cellChat, signaling = pathways.show[i], pairLR.use = LR.show, layout = "chord",
                         color.use = liver_color_code_12)
    dev.off()
    if(j>=nrow(pairLR.CXCL)) break
    j = j + 1}
  if(i>=length(pathways.show)) break
  i = i + 1}





# Automatically save the plots of the all inferred network for quick exploration

# Access all the signaling pathways showing significant communications
pathways.show.all <- cellChat@netP$pathways
# check the order of cell identity to set suitable vertex.receiver
levels(cellChat@idents)
vertex.receiver = seq(1,4)
for (i in 1:length(pathways.show.all)) {
  # Visualize communication network associated with both signaling pathway and individual L-R pairs
  netVisual(cellChat, signaling = pathways.show.all[i], vertex.receiver = vertex.receiver, layout = "hierarchy")
  # Compute and visualize the contribution of each ligand-receptor pair to the overall signaling pathway
  gg <- netAnalysis_contribution(cellChat, signaling = pathways.show.all[i])
  ggsave(filename = paste0("CellChat/output/patient3_liver/NetAnalysis_contribution/20241123_NetAnalysis_contribution_patient3_liver_cluster12_", sprintf("%02d", i), "_", pathways.show.all[i], "_L-R_contribution.pdf"), plot=gg, width = 3, height = 2, units = 'in', dpi = 300)
}



# Visualize cell-cell communication mediated by multiple ligand-receptors or signaling pathways
# Bubble plot
# show all the significant interactions (L-R pairs) from some cell groups (defined by 'sources.use') to other cell groups (defined by 'targets.use')
pdf(file ="CellChat/output/patient3_liver/NetVisual_bubble/20241123_NetVisual_individual_patient3_liver_cluster12_01.pdf", width = 7, height = 6)
netVisual_bubble(cellChat, sources.use = 1, targets.use = c(1:12), remove.isolate = FALSE)
#> Comparing communications on a single object
dev.off()



# save each
i = 1
repeat{
  pdf(file = paste0("CellChat/output/patient3_liver/NetVisual_bubble/20241123_NetVisual_bubble_patient3_liver_cluster12_", sprintf("%02d", i), "_", levels(cellChat@idents)[i], ".pdf"),
      width = 7, heigh = 6)
  netVisual_bubble(cellChat, sources.use = i, targets.use = c(1:12), remove.isolate = FALSE)
  dev.off()
  if(i>=length(levels(cellChat@idents))) break
  i = i + 1
}



# show all the significant interactions (L-R pairs) associated with certain signaling pathways
netVisual_bubble(cellChat, sources.use = 11, targets.use = c(1:12), signaling = pathways.show.all, remove.isolate = FALSE)
#> Comparing communications on a single object

# show all the significant interactions (L-R pairs) based on user's input (defined by `pairLR.use`)
pairLR.use <- extractEnrichedLR(cellChat, signaling = pathways.show.all)
netVisual_bubble(cellChat, sources.use = c(10,11), targets.use = c(1:12), pairLR.use = pairLR.use, remove.isolate = TRUE)
#> Comparing communications on a single object

# Chord diagram
# show all the significant interactions (L-R pairs) from some cell groups (defined by 'sources.use') to other cell groups (defined by 'targets.use')
# show all the interactions sending from Inflam.FIB
netVisual_chord_gene(cellChat, sources.use = 11, targets.use = c(1:5), lab.cex = 0.5,legend.pos.y = 30)

# show all the interactions received by Inflam.DC
netVisual_chord_gene(cellChat, sources.use = c(1,2,3,4), targets.use = 8, legend.pos.x = 15)



# Plot the signaling gene expression distribution using violin/dot plot

plotGeneExpression(cellChat, signaling = "SPP1")

# save each
pathways.show.all <- cellChat@netP$pathways
i = 1
repeat{
  pdf(file = paste0("CellChat/output/patient3_liver/plotGeneExpression/20241123_plotGeneExpression_patient3_liver_cluster12_", sprintf("%02d", i), "_", pathways.show.all[i], ".pdf"),
      width = 12, heigh = 6)
  plotGeneExpression(cellChat, signaling = pathways.show.all[i],
                     color.use = liver_color_code_12)
  dev.off()
  if(i>=length(pathways.show.all)) break
  i = i + 1
}




## Part IV: Systems analysis of cell-cell communication network ----
# Identify signaling roles (e.g., dominant senders, receivers) of cell groups as well as the major contributing signaling
# Compute and visualize the network centrality scores
ptm = Sys.time()

# Compute the network centrality scores
cellChat <- netAnalysis_computeCentrality(cellChat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
pathways.show <- c("SPP1")
netAnalysis_signalingRole_network(cellChat, signaling = pathways.show, width = 12, height = 2.5, font.size = 10)

# save each
pathways.show <- df.net$pathway_name %>% unique()
for (i in 1:length(pathways.show)) {
  pdf(file = paste0("CellChat/output/patient3_liver/NetAnalysis_signalingRole_network/20241123_NetAnalysis_signalingRole_netwrok_patient3_liver_cluster12_", sprintf("%02d", i), "_", pathways.show[i], ".pdf"),
      width = 6, heigh = 3.4)
  netAnalysis_signalingRole_network(cellChat, signaling = pathways.show[i], width = 12, height = 2.5, font.size = 10,
                                    color.use = liver_color_code_12)
  dev.off()
}


# Visualize the dominant senders (sources) and receivers (targets) in a 2D space
# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
gg1 <- netAnalysis_signalingRole_scatter(cellChat)
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
# Signaling role analysis on the cell-cell communication networks of interest
gg2 <- netAnalysis_signalingRole_scatter(cellChat, signaling = pathways.show)
#> Signaling role analysis on the cell-cell communication network from user's input
gg1 + gg2
dev.off()

# Identify signals contributing most to outgoing or incoming signaling of certain cell groups
# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
ht1 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "outgoing", width = 12, height = 6, font.size = 10)
ht2 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "incoming", width = 12, height = 6, font.size = 10)
ht1 + ht2

# save
pathways.show <- df.net$pathway_name %>% unique()
pdf(file = paste0("CellChat/output/patient3_liver/NetAnalysis_signalingRole_heatmap/20241123_NetAnalysis_signalingRole_heatmap_patient3_liver_cluster12", ".pdf"),
    width = 9, heigh = 5)
par(mfrow = c(1,1), xpd=TRUE)
ht1 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "outgoing", width = 8, height = 4, font.size = 10,
                                         color.use = liver_color_code_12)
ht2 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "incoming", width = 8, height = 4, font.size = 10,
                                         color.use = liver_color_code_12)
gg <- ht1 + ht2
gg
dev.off()




# Signaling role analysis on the cell-cell communication networks of interest
ht <- netAnalysis_signalingRole_heatmap(cellChat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)
ht




# Identify global communication patterns to explore how multiple cell types and signaling pathways coordinate together
# Identify and visualize outgoing communication pattern of secreting cells





# Manifold and classification learning analysis of signaling networks
# Identify signaling groups based on their functional similarity
cellChat <- computeNetSimilarity(cellChat, type = "functional")
cellChat <- netEmbedding(cellChat, type = "functional")
#> Manifold learning of the signaling networks for a single dataset
cellChat <- netClustering(cellChat, type = "functional")
#> Classification learning of the signaling networks for a single dataset
# Visualization in 2D-space
netVisual_embedding(cellChat, type = "functional", label.size = 3.5)


# Identify signaling groups based on structure similarity
cellChat <- computeNetSimilarity(cellChat, type = "structural")
cellChat <- netEmbedding(cellChat, type = "structural")
#> Manifold learning of the signaling networks for a single dataset
cellChat <- netClustering(cellChat, type = "structural")
#> Classification learning of the signaling networks for a single dataset
# Visualization in 2D-space
netVisual_embedding(cellChat, type = "structural", label.size = 3.5)



execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> [1] 166.2678





# ..... ..... ----

# trajectory analysis ----


# Monocle 3 ----
# https://cole-trapnell-lab.github.io/monocle3/docs/installation/

# BiocManager::install(c('BiocGenerics', 'DelayedArray', 'DelayedMatrixStats',
#                        'limma', 'lme4', 'S4Vectors', 'SingleCellExperiment',
#                        'SummarizedExperiment', 'batchelor', 'HDF5Array',
#                        'terra', 'ggrastr'))
# devtools::install_github('cole-trapnell-lab/monocle3')
library(monocle3)

# Load data (remove & SCTransform)
PM.obj <- readRDS("/Volumes/T7_JL_2T/Temp_JY_Choi/202409_CosMX/20241123_PM_Seurat_obj_Annotation.rds")
PM.obj
# An object of class Seurat 
# 12390 features across 105624 samples within 2 assays 
# Active assay: SCT (6195 features, 3000 variable features)
# 3 layers present: counts, data, scale.data
# 1 other assay present: Nanostring
# 2 dimensional reductions calculated: pca, umap
# 1 spatial field of view present: R6128_PM



## ... Epithelial cells ----
Idents(PM.obj)
PM.obj_Epi <- subset(PM.obj, idents = c("Epithelial",
                                        "Epithelial (CEACAM6+)",
                                        "Epithelial (IGF2+)",
                                        "Epithelial (KRT5+)",
                                        "Epithelial (IRS2+)",
                                        "Epithelial (ELF3+)",
                                        "Epithelial (OLFM4+)",
                                        "Epithelial (NKD1+)",
                                        "Epithelial (CTSC+)",
                                        "Epithelial (S100A6+)"))



DefaultAssay(PM.obj_Epi) <- 'Nanostring'
# 16GB
options(future.globals.maxSize = 16 * 1024^3) 

library(future)
future::plan("multisession", workers = 4) # do parallel
PM.obj_Epi <- NormalizeData(PM.obj_Epi)








gene_annotation_PM <- as.data.frame(PM.obj_Epi@assays$Nanostring@features@.Data)
gene_annotation_PM$gene_short_name <- rownames(gene_annotation_PM)
gene_annotation_PM$num_cells_expressed <- rowSums(PM.obj_Epi@assays$Nanostring@layers$counts > 0)
gene_annotation_PM$counts <- NULL
gene_annotation_PM$data <- NULL
gene_annotation_PM

# load data
cds_PM_Epi <- new_cell_data_set(PM.obj_Epi@assays$Nanostring@layers$counts,
                                cell_metadata = PM.obj_Epi@meta.data,
                                gene_metadata = gene_annotation_PM)


# Step 1: Normalize and pre-process the data
cds_PM_Epi <- preprocess_cds(cds_PM_Epi, num_dim = 50)

# Step 3: Reduce dimensionality and visualize the results
cds_PM_Epi <- reduce_dimension(cds_PM_Epi)
plot_cells(cds_PM_Epi, label_groups_by_cluster=FALSE,
           color_cells_by = "count_group",
           show_trajectory_graph=FALSE,
           cell_size = 0.5,
           graph_label_size = 5,
           group_label_size = 5)
plot_cells(cds_PM_Epi, label_groups_by_cluster=TRUE,
           label_cell_groups = TRUE, # FALSE for legend
           color_cells_by = "type",
           show_trajectory_graph=FALSE,
           cell_size = 0.5,
           graph_label_size = 5,
           group_label_size = 5)

rownames(cds_PM_Epi)
epi.gene <- c("EPCAM", "KRT8", "CEACAM6", "IFITM1", "FABP1") # Epithelial
plot_cells(cds_PM_Epi,
           genes=epi.gene,
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)

# Step 4: Cluster your cells
cds_PM_Epi <- cluster_cells(cds_PM_Epi)
plot_cells(cds_PM_Epi, color_cells_by = "count_group",
           group_label_size = 5,
           graph_label_size = 2)

# Step 5: Learn the trajectory graph (optional)
# https://rdrr.io/github/cole-trapnell-lab/monocle3/man/plot_cells.html
cds_PM_Epi <- learn_graph(cds_PM_Epi)

# save and load
saveRDS(cds_PM_Epi, file = "/Volumes/T7_JL_2T/Dropbox/project/JY_Choi/CosMX/Trajectory_analysis/Monocle3/20250401_cds_PM_Epi_learn_trajectory.rds")
cds_PM_Epi <- readRDS("/Volumes/T7_JL_2T/Dropbox/project/JY_Choi/CosMX/Trajectory_analysis/Monocle3/20250401_cds_PM_Epi_learn_trajectory.rds")

plot_cells(cds_PM_Epi,
           color_cells_by = "count_group",
           label_groups_by_cluster=FALSE,
           label_cell_groups = TRUE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           labels_per_group = 4,
           cell_size = 0.6,
           graph_label_size = 5,
           group_label_size = 5)

# Order the cells in pseudotime
plot_cells(cds_PM_Epi,
           color_cells_by = "tissue",
           label_cell_groups = FALSE,
           label_leaves=TRUE,
           label_branch_points=TRUE,
           labels_per_group = 4,
           cell_size = 0.6,
           graph_label_size = 5,
           group_label_size = 5)

plot_cells(cds_PM_Epi,
           color_cells_by = "clinical",
           label_cell_groups = FALSE,
           label_leaves=TRUE,
           label_branch_points=TRUE,
           labels_per_group = 4,
           cell_size = 0.6,
           graph_label_size = 5,
           group_label_size = 5)


# Finding genes that change as a function of pseudotime
cds_PM_Epi <- order_cells(cds_PM_Epi)
plot_cells(cds_PM_Epi,
           color_cells_by = "type",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           labels_per_group = 4,
           cell_size = 0.6,
           graph_label_size = 5,
           group_label_size = 5)
plot_cells(cds_PM_Epi,
           color_cells_by = "pseudotime",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           labels_per_group = 4,
           cell_size = 0.6,
           graph_label_size = 5,
           group_label_size = 5)

# patient 7
cds_PM_Epi_patient7_for_plot_cells <- choose_cells(cds_PM_Epi)
#cds_PM_Epi_patient7_for_plot_cells <- cds_PM_Epi[ ,colData(cds_PM_Epi)$fov %in% c("9","10","11","43","44")]
plot_cells(cds_PM_Epi_patient7_for_plot_cells,
           color_cells_by = "pseudotime",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           labels_per_group = 4,
           cell_size = 0.6,
           graph_label_size = 5,
           group_label_size = 5) + xlim(1, 10) +  # x축 범위 설정
  ylim(0.3, 4)    # y축 범위 설정

epi_cds_pr_test_res <- graph_test(cds_PM_Epi, neighbor_graph="principal_graph", cores=4)
pr_deg_ids <- row.names(subset(epi_cds_pr_test_res, q_value < 0.05))
pr_deg_ids_top4 <- rownames(epi_cds_pr_test_res[order(epi_cds_pr_test_res[["q_value"]]), ])[1:4]
pr_deg_ids_top4

plot_cells(cds_PM_Epi, genes = pr_deg_ids_top4,
           show_trajectory_graph=FALSE,
           label_cell_groups=FALSE,
           label_leaves=FALSE)

plot_cells(cds_PM_Epi_patient7_for_plot_cells, genes = c("PSMB2", "HMGB2", "USF2", "ATP5F1D", "STAT1"),
           show_trajectory_graph=FALSE,
           label_cell_groups=FALSE,
           label_leaves=FALSE)



# collect the trajectory-variable genes into modules
gene_module_df <- find_gene_modules(cds_PM_Epi[pr_deg_ids,], resolution=c(10^seq(-6,-1)))

# plot the aggregate module scores within each group of cell types 
cell_group_df <- tibble::tibble(cell=row.names(colData(cds_PM_Epi)),
                                cell_group=colData(cds_PM_Epi)$type)
agg_mat <- aggregate_gene_expression(cds_PM_Epi, gene_module_df, cell_group_df)
row.names(agg_mat) <- stringr::str_c("Module ", row.names(agg_mat))
pheatmap::pheatmap(t(agg_mat),
                   scale="column", clustering_method="ward.D2")

gene_module_df %>% filter(module %in% c(43, 39, 52, 32, 45))
plot_cells(cds_PM_Epi,
           genes=gene_module_df %>% filter(module %in% c(43, 39, 52, 32, 45)),
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)

# clearer view of a gene's dynamics
gene_module_df %>% filter(module %in% c(39)) %>% as.data.frame() # IGF2+ module
IGF2_genes <- c("GLO1", "E2F3", "TRIM38")
IGF2_lineage_cds <- cds_PM_Epi[rowData(cds_PM_Epi)$gene_short_name %in% IGF2_genes,
                               colData(cds_PM_Epi)$type %in% c("Epithelial (IGF2+)")]
IGF2_lineage_cds <- order_cells(IGF2_lineage_cds)

plot_genes_in_pseudotime(IGF2_lineage_cds,
                         color_cells_by="count_group",
                         min_expr=0.5)



# patient7 tissue specific genes
lineage_specific_genes <- c("IL26", "GGA2", "POLE2")
lineage_specific_cds <- cds_PM_Epi[rowData(cds_PM_Epi)$gene_short_name %in% lineage_specific_genes,
                                   colData(cds_PM_Epi)$patients %in% c("7")]
lineage_specific_cds <- order_cells(lineage_specific_cds)

plot_genes_in_pseudotime(lineage_specific_cds,
                         color_cells_by="count_group",
                         min_expr=0.5)

# Analyzing branches in single-cell trajectories
cds_subset <- choose_cells(cds_PM_Epi)
subset_pr_test_res <- graph_test(cds_subset, neighbor_graph="principal_graph", cores=4)
subset_pr_deg_ids <- row.names(subset(subset_pr_test_res, q_value < 0.05))

subset_pr_deg_ids_top4 <- rownames(subset_pr_test_res[order(subset_pr_test_res[["q_value"]]), ])[1:4]
subset_pr_deg_ids_top4

gene_module_df <- find_gene_modules(cds_subset[subset_pr_deg_ids,], resolution=0.001)

agg_mat <- aggregate_gene_expression(cds_subset, gene_module_df)
module_dendro <- hclust(dist(agg_mat))
gene_module_df$module <- factor(gene_module_df$module, 
                                levels = row.names(agg_mat)[module_dendro$order])

plot_cells(cds_subset,
           genes=gene_module_df,
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)

cell_group_df <- tibble::tibble(cell=row.names(colData(cds_subset)),
                                cell_group=colData(cds_subset)$tissue)
agg_mat <- aggregate_gene_expression(cds_subset, gene_module_df, cell_group_df)
row.names(agg_mat) <- stringr::str_c("Module ", row.names(agg_mat))
pheatmap::pheatmap(t(agg_mat),
                   scale="column", clustering_method="ward.D2")


gene_module_df %>% filter(module %in% c(20)) %>% as.data.frame() # Lung module TCF12, SMAD3, PLA2G4E
gene_module_df %>% filter(module %in% c(29)) %>% as.data.frame() # Liver module USF2, DUSP2, RUNX3

patients7_lineage_cds <- cds_subset[rowData(cds_subset)$gene_short_name %in% c("TCF12", "USF2"),
                                    colData(cds_subset)$patients %in% c("7")]
patients7_lineage_cds <- order_cells(patients7_lineage_cds)
plot_genes_in_pseudotime(patients7_lineage_cds,
                         color_cells_by="count_group",
                         min_expr=0.5)

patients7_lineage_cds <- cds_subset[rowData(cds_subset)$gene_short_name %in% c("IL26", "GGA2", "POLE2"),
                                    colData(cds_subset)$patients %in% c("7")]
patients7_lineage_cds <- order_cells(patients7_lineage_cds)
plot_genes_in_pseudotime(patients7_lineage_cds,
                         color_cells_by="count_group",
                         min_expr=0.5)


cds_PM_Epi_patient7 <- cds_PM_Epi[ ,colData(cds_PM_Epi)$patients %in% c("7")]
head(cds_PM_Epi_patient7@colData)
cds_PM_Epi_patient7@colData$patients %>% unique()
pseudotime(cds_PM_Epi_patient7)

cds_PM_Epi_patient7_colon <- cds_PM_Epi_patient7[ ,colData(cds_PM_Epi_patient7)$fov %in% c("9")]
cds_PM_Epi_patient7_colon # 1904 cells

cds_PM_Epi_patient7_liver <- cds_PM_Epi_patient7[ ,colData(cds_PM_Epi_patient7)$fov %in% c("10", "11")]
cds_PM_Epi_patient7_liver # 2413 cells

cds_PM_Epi_patient7_lung <- cds_PM_Epi_patient7[ ,colData(cds_PM_Epi_patient7)$fov %in% c("43", "44")]
cds_PM_Epi_patient7_lung # 4061 cells


# PM.obj_patient 7
# FOV = 9 (colon), 10,11 (liver), 43,44 (lung)
PM.obj_Epi
PM.obj_Epi_patient7 <- subset(x = PM.obj_Epi, subset = fov %in% c(9:11,43,44))

# Colon
PM.obj_Epi_patient7_colon <- subset(x = PM.obj_Epi_patient7, subset = fov %in% c(9))
PM.obj_Epi_patient7_colon

levels(Idents(PM.obj_Epi_patient7_colon))
ImageDimPlot(PM.obj_Epi_patient7_colon, fov = "R6128_PM", axes = TRUE, cols = color_code_19) +
  coord_flip()
ImageDimPlot(PM.obj_Epi_patient7_colon, fov = "R6128_PM", cells = WhichCells(PM.obj_Epi_patient7_colon, expression = fov == "9"),
             cols = color_code_19, size = 2, flip_xy = FALSE)

ImageFeaturePlot(PM.obj_Epi_patient7_colon, fov = "R6128_PM", features = "KRT17", max.cutoff = "q95",
                 size = 2) + coord_flip()

ps_time_patient7_colon <- pseudotime(cds_PM_Epi_patient7_colon)
ps_time_patient7_colon %>% length() # 1904

# Add to Seurat object
PM.obj_Epi_patient7_colon$pseudotime <- ps_time_patient7_colon[colnames(PM.obj_Epi_patient7_colon)]
PM.obj_Epi_patient7_colon$pseudotime %>% min() # 0
PM.obj_Epi_patient7_colon$pseudotime %>% max() # Inf
PM.obj_Epi_patient7_colon$pseudotime %>% sort() %>% head()
PM.obj_Epi_patient7_colon$pseudotime %>% sort() %>% tail()
PM.obj_Epi_patient7_colon$pseudotime[!is.infinite(PM.obj_Epi_patient7_colon$pseudotime)] %>% max() # 18.09266

# replace Inf to max + 5
PM.obj_Epi_patient7_colon$pseudotime[is.infinite(PM.obj_Epi_patient7_colon$pseudotime)] <- 23
PM.obj_Epi_patient7_colon$pseudotime %>% max() # 23


ImageFeaturePlot(PM.obj_Epi_patient7_colon, fov = "R6128_PM", features = "pseudotime", 
                 min.cutoff = 5, # minimum
                 max.cutoff = 20, # maximum
                 # max.cutoff = "q95", 
                 size = 2) + coord_flip()

# Liver
PM.obj_Epi_patient7_liver <- subset(x = PM.obj_Epi_patient7, subset = fov %in% c(11))
PM.obj_Epi_patient7_liver

levels(Idents(PM.obj_Epi_patient7_liver))
ImageDimPlot(PM.obj_Epi_patient7_liver, fov = "R6128_PM", axes = TRUE, cols = color_code_19) +
  coord_flip()
ImageDimPlot(PM.obj_Epi_patient7_liver, fov = "R6128_PM", cells = WhichCells(PM.obj_Epi_patient7_liver, expression = fov == "10"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj_Epi_patient7_liver, fov = "R6128_PM", cells = WhichCells(PM.obj_Epi_patient7_liver, expression = fov == "11"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageFeaturePlot(PM.obj_Epi_patient7_liver, fov = "R6128_PM", features = "KRT17", max.cutoff = "q95",
                 size = 2) + coord_flip()

ps_time_patient7_liver <- pseudotime(cds_PM_Epi_patient7_liver)
ps_time_patient7_liver %>% length() # 2413

# 
PM.obj_Epi_patient7_liver$pseudotime <- ps_time_patient7_liver[colnames(PM.obj_Epi_patient7_liver)]
PM.obj_Epi_patient7_liver$pseudotime %>% min() # 4.780942e-08
PM.obj_Epi_patient7_liver$pseudotime %>% max() # Inf
PM.obj_Epi_patient7_liver$pseudotime %>% sort() %>% head()
PM.obj_Epi_patient7_liver$pseudotime %>% sort() %>% tail()
PM.obj_Epi_patient7_liver$pseudotime[!is.infinite(PM.obj_Epi_patient7_liver$pseudotime)] %>% max() # 20.39519

# replace Inf to max + 5
PM.obj_Epi_patient7_liver$pseudotime[is.infinite(PM.obj_Epi_patient7_liver$pseudotime)] <- 25
PM.obj_Epi_patient7_liver$pseudotime %>% max() # 25


ImageFeaturePlot(PM.obj_Epi_patient7_liver, fov = "R6128_PM", features = "pseudotime",
                 min.cutoff = 5, 
                 max.cutoff = 20, 
                 # max.cutoff = "q95", 
                 size = 2) + coord_flip()


# Lung
PM.obj_Epi_patient7_lung <- subset(x = PM.obj_Epi_patient7, subset = fov %in% c(44))
PM.obj_Epi_patient7_lung

levels(Idents(PM.obj_Epi_patient7_lung))
ImageDimPlot(PM.obj_Epi_patient7_lung, fov = "R6128_PM", axes = TRUE, cols = color_code_19) +
  coord_flip()
ImageDimPlot(PM.obj_Epi_patient7_lung, fov = "R6128_PM", cells = WhichCells(PM.obj_Epi_patient7_lung, expression = fov == "43"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageDimPlot(PM.obj_Epi_patient7_lung, fov = "R6128_PM", cells = WhichCells(PM.obj_Epi_patient7_lung, expression = fov == "44"),
             cols = color_code_19, size = 2, flip_xy = FALSE)
ImageFeaturePlot(PM.obj_Epi_patient7_lung, fov = "R6128_PM", features = "KRT17", max.cutoff = "q95",
                 size = 2) + coord_flip()

ps_time_patient7_lung <- pseudotime(cds_PM_Epi_patient7_lung)
ps_time_patient7_lung %>% length() # 4061


PM.obj_Epi_patient7_lung$pseudotime <- ps_time_patient7_lung[colnames(PM.obj_Epi_patient7_lung)]
PM.obj_Epi_patient7_lung$pseudotime %>% min() # 0
PM.obj_Epi_patient7_lung$pseudotime %>% max() # Inf
PM.obj_Epi_patient7_lung$pseudotime %>% sort() %>% head()
PM.obj_Epi_patient7_lung$pseudotime %>% sort() %>% tail()
PM.obj_Epi_patient7_lung$pseudotime[!is.infinite(PM.obj_Epi_patient7_lung$pseudotime)] %>% max() # 13.66816

# replace Inf to max + 5
PM.obj_Epi_patient7_lung$pseudotime[is.infinite(PM.obj_Epi_patient7_lung$pseudotime)] <- 18
PM.obj_Epi_patient7_lung$pseudotime %>% max() # 18


ImageFeaturePlot(PM.obj_Epi_patient7_lung, fov = "R6128_PM", features = "pseudotime",
                 min.cutoff = 5,
                 max.cutoff = 20,
                 # max.cutoff = "q95", 
                 size = 2) + coord_flip()





PM.obj_Epi_patient7_colon$pseudotime[is.na(PM.obj_Epi_patient7_colon$pseudotime)]
PM.obj_Epi_patient7_liver$pseudotime[is.na(PM.obj_Epi_patient7_liver$pseudotime)]
PM.obj_Epi_patient7_lung$pseudotime[is.na(PM.obj_Epi_patient7_lung$pseudotime)]

# Sanity check for pseudotime distribution
df_ps <- data.frame(tissue = c(rep("colon", length(PM.obj_Epi_patient7_colon$pseudotime)),
                               rep("liver", length(PM.obj_Epi_patient7_liver$pseudotime)),
                               rep("lung", length(PM.obj_Epi_patient7_lung$pseudotime))),
                    ps = c(PM.obj_Epi_patient7_colon$pseudotime,
                           PM.obj_Epi_patient7_liver$pseudotime,
                           PM.obj_Epi_patient7_lung$pseudotime))
ps_density <- density(df_ps$ps)
# AF_max_density <- AF_density$x[which.max(AF_density$y)]
df_ps$tissue <- factor(df_ps$tissue, levels = c("colon", "liver", "lung"))
ggplot(df_ps, aes(x = ps, colour = tissue)) +
  geom_histogram(binwidth = 0.02, alpha = 0.6, position = "dodge", fill = "white", color = "black") +
  labs(#title = tissue,
    x = "pseudotime", y = "Frequency") +
  theme_bw() +
  theme(axis.text.x = element_text(size = 10),
        axis.ticks.length = unit(5, "pt"), 
        axis.ticks = element_line(size = 0.5),
        panel.grid.minor = element_line(size = 0.5, linetype = 'blank', color = "gray80")) +
  coord_cartesian(xlim = c(0, 25)) +
  #scale_x_continuous(breaks = seq(0, 25, by = 0.1)) + 
  # annotate("text", x = 0.3, y = Inf, label = paste("VAF =", round(0.3, 2)), vjust = 2, hjust = 1.5, color = "red", angle = 90) +
  # geom_vline(xintercept = 0.3, color = "red", linetype = "dashed", size = 1, show.legend = FALSE) +
  geom_density(aes(y = ..count.. * 0.5), alpha = 0.2, fill = "pink") +
  scale_color_manual(values=c("#F8766D", "#619CFF", "#00BA38"))











