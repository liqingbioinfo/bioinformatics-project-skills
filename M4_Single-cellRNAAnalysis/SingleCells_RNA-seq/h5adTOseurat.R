#Conda activate MeDuSA_Seurat

library(reticulate)
library(Seurat)
sc <- import("scanpy")
atlas.data <- sc$read_h5ad("/nobackup/sbcs/liq17/GTEx/GeneExpression/SingleCellsRNAs/single-cell_v9_snrna-seq-data_GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad")
counts <- t(as.matrix(atlas.data$layers["counts"]))

colnames(counts) <-  atlas.data$obs_names$to_list()
rownames(counts) <-  atlas.data$var_names$to_list()
counts <- Matrix::Matrix(as.matrix(counts), sparse = T)
seurat <- CreateSeuratObject(counts)
seurat <- AddMetaData(seurat,  atlas.data$obs)
saveRDS(seurat, file="GTEX_v9_snRNA_atlas.RDS")

counts_breast = counts[ , grepl("breast" , colnames(counts))]
seurat_breast <- CreateSeuratObject(counts_breast)
saveRDS(seurat_breast, file="GTEX_v9_snRNA_breast.RDS")

counts_lung = counts[ , grepl("lung" , colnames(counts))]
seurat_lung <- CreateSeuratObject(counts_lung)
saveRDS(seurat_lung, file="GTEX_v9_snRNA_lung.RDS")

counts_prostate = counts[ , grepl("prostate" , colnames(counts))]
seurat_prostate <- CreateSeuratObject(counts_prostate)
saveRDS(seurat_prostate, file="GTEX_v9_snRNA_prostate.RDS")