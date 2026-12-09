######## Standard loading and saving data
# Read data from barcodes, features and matrix:
x=Read10X(data.dir=“”) [data.dir includes three files: barcodes.tsv, features.tsv, matrix.mtx]
library(tidyverse)
# Create and view Seurat Objects
x_seu=CreatSeuratObject(counts=x, project=“NML_I”, min.cells=3, min.features=200)
# View Seurat objects:
x_seu
colnames(x_seu[])
rownames(x_seu[])
view(x_seu)
view(x_seu.data)
# Save Seurat objects:
saveRDS(x_seu, file=“”)


###################################################################
###########################Video 4#################################
###################################################################

######## Standard pre-processing workflow
# Quality control and selecting cells for further analysis
# Data normalization 
# Identification of highly variable features (feature selection)
# Data scaling

##### QC metrics: "nFeature_RNA", "nCount_RNA", "percent.mt" 

# Low-quality cells or empty droplets often have very few genes (low nFeature_RNA & nCount_RNA)
# Cell doublets or multiplets have high values of nFeature_RNA & nCount_RNA
# Low-quality/dying cells often have high percentage of mitochondrial genes(percent.mt)


# nFeature_RNA is the number of genes detected in each cell. 
# nCount_RNA is the total number of molecules detected within a cell. 
# Low nFeature_RNA for a cell indicates that it may be dead/dying or an empty droplet. 
# High nCount_RNA and/or nFeature_RNA indicates that the "cell" may in fact be a doublet (or multiplet). 
# In combination with %mitochondrial reads, removing outliers from these groups removes most doublets/dead cells/empty droplets, 
# hence why filtering is a common pre-processing step.

# The NormalizeData step is basically just ensuring expression values across cells are on a comparable scale. 
# By default, it will divide counts for each gene by the total counts in the cell, 
# multiply that value for each gene by the scale.factor (10,000 by default), and then natural log-transform them.

# view QC metrics

view(MergedNML@meta.data)

range(MergedNML$nFeature_RNA)

range(MergedNML$nCount_RNA)

# store mitochondrial percentage in object meta data
MergedNML <- PercentageFeatureSet(MergedNML, pattern = "^MT-", col.name = "percent.mt")

view(MergedNML@meta.data)

range(MergedNML$percent.mt)

##### Selecting cells for further analysis
# Visualize QC metrics as a violin plot

VlnPlot(MergedNML, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

MergedNML

MergedNML <- subset(MergedNML, subset = nFeature_RNA > 500 & nFeature_RNA < 4000 & nCount_RNA < 20000 & percent.mt < 10)

VlnPlot(MergedNML, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

MergedNML

# Save our Seurat object

saveRDS(MergedNML, file="../Seurat Video Tutorials/MergedNML.RDS")

###################################################################
###########################Video 5#################################
###################################################################

######## Standard pre-processing workflow
# Quality control and selecting cells for further analysis
# Data normalization (NormalizeData)
# Feature selection/Identification of highly variable features (FindVariableFeatures)
# Data scaling (ScaleData)

View(MergedNML)

# Data normalization
MergedNML@assays[["RNA"]]@data@x

MergedNML <- NormalizeData(MergedNML, 
     normalization.method ="LogNormalize", scale.factor = 10000)

MergedNML@assays[["RNA"]]@data@x

# Identification of highly variable features (feature selection)
MergedNML

MergedNML <- FindVariableFeatures(MergedNML, 
          selection.method = "vst", nfeatures = 2000)

MergedNML

# Top features and featurePlot
MergedNML@assays[["RNA"]]@var.features
VariableFeaturePlot(MergedNML)

# Data scaling
MergedNML <- ScaleData(MergedNML) #2000 identified variable features 

all.genes <- rownames(MergedNML)
MergedNML <- ScaleData(MergedNML, features = all.genes) 

MergedNML@assays[["RNA"]]@data@x

View(MergedNML@commands)


######## Standard pre-processing workflow
# Quality control and selecting cells for further analysis
# Data normalization (NormalizeData)
# Feature selection/Identification of highly variable features (FindVariableFeatures)
# Data scaling (ScaleData)

View(MergedNML)

# Data normalization
MergedNML@assays[["RNA"]]@data@x

MergedNML <- NormalizeData(MergedNML, 
                           normalization.method ="LogNormalize", scale.factor = 10000)

MergedNML@assays[["RNA"]]@data@x

# Identification of highly variable features (feature selection)
MergedNML

MergedNML <- FindVariableFeatures(MergedNML, 
                                  selection.method = "vst", nfeatures = 2000)

MergedNML

# Top features and featurePlot

MergedNML@assays[["RNA"]]@var.features
VariableFeaturePlot(MergedNML)

# Data scaling
MergedNML <- ScaleData(MergedNML) #2000 identified variable features 

all.genes <- rownames(MergedNML)
MergedNML <- ScaleData(MergedNML, features = all.genes) 

MergedNML@assays[["RNA"]]@scale.data

View(MergedNML@commands)

## Save our Seurat object 
saveRDS(MergedNML, file="../Seurat Video Tutorials/MergedNML.RDS")