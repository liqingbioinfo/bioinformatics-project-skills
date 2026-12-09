library(reticulate)
library(Seurat)
library(tidyverse)
library("magrittr")
library("AnnotationHub")
library("ggplot2")
sc <- import("scanpy")

##https://hbctraining.github.io/scRNA-seq/lessons/04_SC_quality_control.html

########################################################
##########Step 1: Load in datasets#####################
########################################################

tissue="breast"
studied_file_name=paste0("GTEX_v9_snRNA_",tissue,".RDS")
seuratobj<-readRDS(studied_file_name)

########################################################
####Step 2: Data preprocessing, Quality Control#########
########################################################

# Add number of genes per UMI for each cell to metadata
seuratobj$log10GenesPerUMI <- log10(seuratobj$nFeature_RNA) / log10(seuratobj$nCount_RNA)


# Compute percent mito ratio
seuratobj$mitoRatio <- PercentageFeatureSet(object = seuratobj, pattern = "^MT-")
seuratobj$mitoRatio <- seuratobj@meta.data$mitoRatio / 100

# Create metadata dataframe
metadata <- seuratobj@meta.data

# Add cell IDs to metadata
metadata$cells <- rownames(metadata)

# Rename columns
metadata <- metadata %>% dplyr::rename(seq_folder = orig.ident, nUMI = nCount_RNA, nGene = nFeature_RNA)

# Add metadata back to Seurat object
seuratobj@meta.data <- metadata
                           
# Create .RData object to load at any time
save(seuratobj, file=studied_file_name)

# Filter out low quality reads using selected thresholds - these will change with experiment
filtered_seurat <- subset(x = seuratobj, 
                         subset= (nUMI >= 500) & 
                           (nGene >= 250) & 
                           (log10GenesPerUMI > 0.80) & 
                           (mitoRatio < 0.20))

# Output a logical vector for every gene on whether the more than zero counts per cell
# Extract counts
counts <- GetAssayData(object = filtered_seurat, slot = "counts")

# Output a logical vector for every gene on whether the more than zero counts per cell
nonzero <- counts > 0

# Sums all TRUE values and returns TRUE if more than 10 TRUE values per gene
keep_genes <- Matrix::rowSums(nonzero) >= 10

# Only keeping those genes expressed in more than 10 cells
filtered_counts <- counts[keep_genes, ]

# Reassign to filtered Seurat object
filtered_seurat <- CreateSeuratObject(filtered_counts, meta.data = filtered_seurat@meta.data)

# Create .RData object to load at any time
save(filtered_seurat, file=paste0("GTEX_v9_snRNA_",tissue,"_afterQC.rds"))

###########################################################
####Step 3: Data normalization, scaling, Intergration######
###########################################################
tissue="breast"
file_name=paste0("GTEX_v9_snRNA_",tissue,"_afterQC.rds")
seuratobj<-readRDS(file = file_name)

# Log normalize single cell RNA data
seuratobj <- NormalizeData(seuratobj, 
     normalization.method ="LogNormalize", scale.factor = 10000)

# # assign each cell a score, based on its expression of G2/M and S phase markers. [https://github.com/hbctraining/scRNA-seq/blob/master/lessons/cell_cycle_scoring.md]
# seuratobj <- CellCycleScoring(seuratobj, 
#                               g2m.features = g2m_genes, 
#                               s.features = s_genes)
# 
# # Identify the most variable genes
# seuratobj <- FindVariableFeatures(seuratobj, 
#                                      selection.method = "vst",
#                                      nfeatures = 2000, 
#                                      verbose = FALSE)
# # Perform PCA
# seuratobj <- ScaleData(seuratobj) #2000 identified variable features 
# seuratobj <- RunPCA(seuratobj, features = VariableFeatures(object = seuratobj))
# # Plot the PCA colored by cell cycle phase
# pca <- DimPlot(seuratobj,
#         reduction = "pca",
#         group.by= "Phase",
#         split.by = "Phase")
# ggsave(pca, "pca.pdf")

# # Perform UMAP
# seuratobj <- RunUMAP(seuratobj, 
#                      reduction = "pca", 
#                      dims = 1:40)

# ###We do not see large differences due to cell cycle phase. Based on this plot, we would not regress out the variation due to cell cycle.

####SCTransform
options(future.globals.maxSize = 4000 * 1024^2)
s_genes=readRDS("s_genes.rds")
g2m_genes=readRDS("g2m_genes.rds")

seuratobj <- NormalizeData(seuratobj, 
                           normalization.method ="LogNormalize", scale.factor = 10000)

seuratobj <- CellCycleScoring(seuratobj, 
                              g2m.features = g2m_genes, 
                              s.features = s_genes)

seuratobj <- SCTransform(seuratobj,vars.to.regress = c("mitoRatio"))

saveRDS(seuratobj, "GTEX_v9_snRNA_breast_SCT.rds")

####Integrate samples using shared highly variable genes

# Select the most variable features to use for integration  [!!! require multiple seurat objects]   <---Should be split seurat objects by samples?
# integ_features <- SelectIntegrationFeatures(object.list = seuratobj, 
#                                             nfeatures = 3000) 
# 
# # Prepare the SCT list object for integration
# split_seurat <- PrepSCTIntegration(object.list = seuratobj, 
#                                    anchor.features = integ_features)
# 
# # Find best buddies - can take a while to run
# integ_anchors <- FindIntegrationAnchors(object.list = seuratobj, 
#                                         normalization.method = "SCT", 
#                                         anchor.features = integ_features)
# 
# # Integrate across conditions
# seurat_integrated <- IntegrateData(anchorset = integ_anchors, 
#                                    normalization.method = "SCT")
# 
# # Save integrated seurat object
# saveRDS(seurat_integrated, "integrated_seurat.rds")

############################################
########Step 4: Cultering ##################
############################################

# Determine the K-nearest neighbor graph
seuratobj <- FindNeighbors(object = seuratobj, graph.name = "test", dims = 1:40)

# Determine the clusters for various resolutions
DefaultAssay(sce) <- "integrated"

seuratobj <- FindClusters(object = seuratobj, graph.name = "test", resolution = c(0.4, 0.6, 0.8, 1.0, 1.4), algorithm = 1, verbose = TRUE)  #DefaultAssay(seuratobj) <- "SCT"

####Plot cluster figures
# Assign identity of clusters
Idents(object = seuratobj) <- "test_res.0.6"
D1 = DimPlot(seuratobj,
        reduction = "umap",
        label = TRUE,
        label.size = 6)
ggsave("breast_clusters_0.6.png",D1)


Idents(object = seuratobj) <- "test_res.1"
D2 = DimPlot(seuratobj,
             reduction = "umap",
             label = TRUE,
             label.size = 6)
ggsave("breast_clusters_1.png",D2)

saveRDS(seuratobj, "GTEX_v9_snRNA_breast_clustered.rds")

###################################################
########Step 5: Identify marker genes ##################
###################################################

# Find markers for every cluster compared to all remaining cells, report only the positive ones
markers <- FindAllMarkers(object = seuratobj, 
                          only.pos = TRUE,
                          logfc.threshold = 0.25)  
fwrite(as.data.frame(markers),"AllMarkers.csv")

#Identification of conserved markers in all conditions
DefaultAssay(seuratobj) <- "RNA"

for (i in 1:14){
  cluster_conserved_markers <- FindConservedMarkers(seurat_integrated,
                                                     ident.1 = i,
                                                     grouping.var = "sample",
                                                     only.pos = TRUE,
                                                     logfc.threshold = 0.25)
  fwrite(as.data.frame(cluster_conserved_markers),paste0("cluster_conserved_markers",i,".csv"))
}





