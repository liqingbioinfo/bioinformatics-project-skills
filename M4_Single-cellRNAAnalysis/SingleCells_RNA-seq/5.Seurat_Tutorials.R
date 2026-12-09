## Conda activate MeduSA-seurat
#library(reticulate)
library(Seurat)
library(SeuratData)
library(BPCells)
library(dplyr)
options(Seurat.object.assay.version = "v5")

##LOAD Datasets
pbmc3k <- LoadData("pbmc3k")
mousebrain1m <- readRDS("/brahms/hartmana/vignette_data/1p3_million_mouse_brain.rds")

##RNA assay is of the Assay5 class
#check active assay
DefaultAssay(pbmc3k)
pbmc3k@active.assay
#select assay:  obj[["RNA"]]  OR obj$RNA
class(pbmc3k$RNA)
class(mousebrain1m[["RNA"]])


##Access and store expression data
# access the counts matrix from the RNA assay
counts_matrix <- pbmc3k$RNA$counts
# Add a layer
# Equivalent to running pbmc3k <-NormalizeData(pbmc3k)
pbmc3k[["RNA"]]$data <- NormalizeData(pbmc3k[["RNA"]]$counts)
# Delete a layer
pbmc3k[["RNA"]]$data <- NULL


##Access cell names and metadata
#Get cell names. Since Seurat v5 object doesn’t require all assays have the same cells, 
#Cells() is designed to get cell names of the default assay and 
#colnames() is deigned to get cell names of the entire object
# get all object metadata
pbmc_metadata <- pbmc3k[[]]
# get list of metadata columns
colnames(pbmc_metadata)
# get annotations stored in metadata
annotations <- pbmc3k$seurat_annotations


##Create Seurat or Assay objects
# Read10X() takes in 10X reads files
# CreateAssay5Object(count) create assays
# CreateSeuratObject(assay) create seurat objects
# create v5 assays
options(Seurat.object.assay.version = "v5")
pbmc.counts <- Read10X(data.dir = "/brahms/hartmana/vignette_data/pbmc3k/filtered_gene_bc_matrices/hg19/")
# create a v5 assay
assay.v5 <- CreateAssay5Object(counts = pbmc.counts)
# create a Seurat object based on this assay
pbmc3k_slim <- CreateSeuratObject(assay.v5)

##Working with layers   
#check all avail layers:  Layers(obj$RNA)
#access one layer:  obj$RNA$counts
# Seurat v5 assays store data in layers. 
# These layers can store raw, un-normalized counts (layer='counts'), 
# normalized data (layer='data'), 
# or z-scored/variance-stabilized data (layer='scale.data').
# gene names for differentially expressed :  var.features 

# by default, creates an RNA assay with a counts layer
obj <- CreateSeuratObject(counts = pbmc.counts)
# creates a normalized data layer
obj <- NormalizeData(obj, verbose = FALSE)
# extract only the layer names from an assay
Layers(obj[["RNA"]])

