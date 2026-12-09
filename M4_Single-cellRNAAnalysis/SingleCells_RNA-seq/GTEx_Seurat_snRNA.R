## Conda activate MeduSA-seurat
library(reticulate)
library(Seurat)
library(devtools)
library(dplyr)
library(ggplot2)
library(data.table)

###Convert h5ad format into seurat objects and save as RDS
#make sure you have python installed. This works with Python 3.8.5
#if you don't already have it, install the python "scanpy" package using reticulate use the following to install it:
#py_install("scanpy")
#conda install -c conda-forge scanpy 
sc <- import("scanpy")
atlas.data <- sc$read_h5ad("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/single-cell_v9_snrna-seq-data_GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad")
counts <- t(as.matrix(atlas.data$layers["counts"]))
colnames(counts) <-  atlas.data$obs_names$to_list()
rownames(counts) <-  atlas.data$var_names$to_list()
counts <- Matrix::Matrix(as.matrix(counts), sparse = T)
seurat <- CreateSeuratObject(counts)
seurat <- AddMetaData(seurat,  atlas.data$obs)
saveRDS(seurat, file="GTEX_v9_snRNA_atlas.RDS")

obj <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas.RDS")
obj_meta <- obj[[]]    # obj@meta.data  Generate meta.data
obj = AddMetaData(object = obj, metadata = obj_meta)
obj_breast <- subset(obj, Tissue=="Breast") # Breast, Prostate, Lung
obj_prad <- subset(obj, Tissue=="Prostate") # Breast, Prostate, Lung
obj_lung <- subset(obj, Tissue=="Lung") # Breast, Prostate, Lung

saveRDS(obj_breast, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast.RDS")
saveRDS(obj_prad, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_prostate.RDS")
saveRDS(obj_lung, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_lung.RDS")

########################################
######1. Load seurat object and QC######
########################################
obj_breast <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast.RDS")
obj_prad <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_prostate.RDS")
obj_lung <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_lung.RDS")

# Add number of genes per UMI for each cell to metadata
obj_breast$log10GenesPerUMI <- log10(obj_breast$nFeature_RNA) / log10(obj_breast$nCount_RNA)
# Compute percent mito ratio
obj_breast$mitoRatio <- PercentageFeatureSet(object = obj_breast, pattern = "^MT-")
obj_breast$mitoRatio <- obj_breast@meta.data$mitoRatio / 100

# Create metadata dataframe
metadata <- obj_breast@meta.data
# Add cell IDs to metadata
metadata$cells <- rownames(metadata)
# Rename columns
metadata <- metadata %>%
        dplyr::rename(seq_folder = orig.ident,
                      nUMI = nCount_RNA,
                      nGene = nFeature_RNA)
					  
# Add metadata back to Seurat object
obj_breast@meta.data <- metadata
saveRDS(obj_breast, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast.RDS")


#=============================================================================================================#
obj_breast <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast.RDS")

#Cell-level filtering
# Filter out low quality reads using selected thresholds - these will change with experiment
filtered_seurat <- subset(x = obj_breast, 
                         subset= (nUMI >= 500) & 
                           (nGene >= 250) & 
                           (log10GenesPerUMI > 0.80) & 
                           (mitoRatio < 0.20))
						   
#Gene level filtering 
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

################################################################
###2. Load seurat object after QC, normalization and PCA########
################################################################

##Check if cell variations caused by cell cycles
g2m_genes <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/g2m_genes.rds")
s_genes <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/s_genes.rds")

# Normalize the counts
seurat_phase <- NormalizeData(filtered_seurat)  #obj.active.assay="RNA"
# Score cells for cell cycle
seurat_phase <- CellCycleScoring(seurat_phase, 	#obj.active.assay="RNA"
                                 g2m.features = g2m_genes, 
                                 s.features = s_genes)

# Identify the most variable genes				#obj.active.assay="RNA"
seurat_phase <- FindVariableFeatures(seurat_phase, 
                     selection.method = "vst",
                     nfeatures = 2000, 
                     verbose = FALSE)

# Scale the counts								#obj.active.assay="RNA"
seurat_phase <- ScaleData(seurat_phase)

# Perform PCA
seurat_phase <- RunPCA(seurat_phase)			#obj.active.assay="RNA"
p <- DimPlot(seurat_phase,reduction = "pca",group.by= "Phase",split.by = "Phase")
ggsave(p, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/breast_pca_cell_cycles.png")


#### SCTransform
#adjust the limit for allowable object sizes within R (Default is 500 * 1024 ^ 2 = 500 Mb)
options(future.globals.maxSize = 4000 * 1024^2)

#A1: split by SampleIDs
split_seurat <- SplitObject(filtered_seurat, split.by = "Participant ID")

split_seurat <- split_seurat[c("GTEX-1R9PN", "GTEX-1CAMS", "GTEX-1MCC2")] # unique(unlist(filtered_seurat@meta.data[["Participant ID"]]))
for (i in 1:length(split_seurat)) {
    split_seurat[[i]] <- NormalizeData(split_seurat[[i]], verbose = TRUE)
    split_seurat[[i]] <- CellCycleScoring(split_seurat[[i]], g2m.features=g2m_genes, s.features=s_genes)
    split_seurat[[i]] <- SCTransform(split_seurat[[i]], vars.to.regress = c("mitoRatio"))
    }

saveRDS(split_seurat, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_splitID_12.RDS")

#A2: do not split
g2m_genes <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/g2m_genes.rds")
s_genes <- readRDS("/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/s_genes.rds")
filtered_seurat <- NormalizeData(filtered_seurat, verbose = TRUE)
filtered_seurat <- CellCycleScoring(filtered_seurat, g2m.features=g2m_genes, s.features=s_genes)

# Identify the most variable genes				#obj.active.assay="RNA"
filtered_seurat <- FindVariableFeatures(filtered_seurat, selection.method = "vst", nfeatures = 2000, verbose = FALSE)

# Scale the counts								#obj.active.assay="RNA"
filtered_seurat <- ScaleData(filtered_seurat)
# SCTransform [Usually for Intergratation]
filtered_seurat <- SCTransform(filtered_seurat, vars.to.regress = c("mitoRatio"))
saveRDS(filtered_seurat, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_12.RDS")

###2.a Intergratation, [For differernt conditions/datasets/modalities]. Skip for GTEx 



##############################
#####3. Clustering###########
#############################

##PCA, UMAP, Crucial for some old methods, Before Clustering 
DefaultAssay(obj_breast) <- "RNA"
filtered_seurat <- RunPCA(filtered_seurat)     ##RunPCA() should on RNA 
p<-DimHeatmap(filtered_seurat)
ggsave(p, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_12_pca.jpg")  ### Blank for png

##We typically build the graphs used for clustering (via FindNeighbors) in PCA space and 
##use umap/tsne for visualization though you could explore using umap for graph building as well.
filtered_seurat <- RunUMAP(filtered_seurat, dims = 1:40, reduction = "pca") 
p<-DimPlot(filtered_seurat,reduction = "umap",label = TRUE, label.size = 6)
ggsave(p, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_12_umap.png")

RunUMAP(filtered_seurat, dims = 1:3, n.components = 5)
##Elbow plot
p <- ElbowPlot(object = filtered_seurat, ndims = 40)
ggsave(p, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_12_elbow.png")


##Clustering 
#DefaultAssay(filtered_seurat) <- "RNA"
# Determine the K-nearest neighbor graph
filtered_seurat <- FindNeighbors(object = filtered_seurat, dims = 1:40)
                         
# Determine the clusters for various resolutions                                
filtered_seurat <- FindClusters(object = filtered_seurat,resolution = c(0.4, 0.6, 0.8, 1.0, 1.4))
head(filtered_seurat@meta.data)

# Run & plot UMAP
filtered_seurat <- RunUMAP(filtered_seurat, dims = 1:40,reduction = "pca") #dims = 1:40,reduction = "pca"

# Assign identity of clusters
resoluation="res.1"
Idents(object = filtered_seurat) <- paste0("RNA_snn_",resoluation)

p <- DimPlot(filtered_seurat,reduction = "umap",label = TRUE, label.size = 6)
ggsave(p, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_12_cl_umap.png")

p<- DimPlot(filtered_seurat, label = TRUE, split.by = "Participant ID")  + NoLegend()
ggsave(p, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_12_clByPar_umap.png")

saveRDS(filtered_seurat, file="/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_123.RDS")

##########################################################
#####4. Identification of cell cluster marker genes#######
##########################################################

# Find markers for every cluster compared to all remaining cells, report only the positive ones
allmarkers <- FindAllMarkers(object = filtered_seurat, only.pos = TRUE, logfc.threshold = 0.25)
fwrite(as.data.frame(allmarkers),"/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_allmarkers.csv")

# Save counts file and meta file
counts_matrix <- as.data.frame(filtered_seurat[["RNA"]]$counts)
fwrite(counts_matrix, "/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_counts.csv",row.names = TRUE, col.names = TRUE)

meta_matrix <- as.data.frame(filtered_seurat@meta.data)
fwrite(meta_matrix, "/work/long_lab/qli/postdoc/MethExpr/GTEx_SingleCells/GTEX_v9_snRNA_atlas_breast_meta.csv",row.names = TRUE, col.names = TRUE)