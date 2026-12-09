###pip install scanpy
#conda activate polyfun

import scanpy
import numpy as np
import pandas as pd

x = scanpy.read('./single-cell_v9_snrna-seq-data_GTEx_8_tissues_snRNAseq_atlas_071421.public_obs.h5ad')


###https://scanpy.readthedocs.io/en/stable/usage-principles.html
###At the most basic level, an AnnData object adata stores a data matrix adata.X, annotation of observations adata.obs and variables adata.var as pd.DataFrame and unstructured annotation adata.uns as dict. Names of observations and variables can be accessed via adata.obs_names and adata.var_names, respectively. AnnData objects can be sliced like dataframes, for example, adata_subset = adata[:, list_of_gene_names]. For more, see this blog post.

# >>> x
# AnnData object with n_obs × n_vars = 209126 × 17695
    # obs: 'n_genes', 'fpr', 'tissue', 'prep', 'individual', 'nGenes', 'nUMIs', 'PercentMito', 'PercentRibo', 'Age_bin', 'Sex', 'Sample ID', 'Participant ID', 'Sample ID short', 'RIN score from PAXgene tissue Aliquot', 'RIN score from Frozen tissue Aliquot', 'Autolysis Score', 'Sample Ischemic Time (mins)', 'Tissue Site Detail', 'scrublet', 'scrublet_score', 'barcode', 'batch', 'n_counts', 'tissue-individual-prep', 'Broad cell type', 'Granular cell type', 'introns', 'junctions', 'exons', 'sense', 'antisense', 'intergenic', 'batch-barcode', 'exon_ratio', 'intron_ratio', 'junction_ratio', 'log10_nUMIs', 'leiden', 'leiden_tissue', 'Tissue composition', 'Cell types level 2', 'Cell types level 3', 'Broad cell type numbers', 'Broad cell type (numbers)', 'Tissue', 'channel'
    # var: 'gene_ids', 'Chromosome', 'Source', 'Start', 'End', 'Strand', 'gene_name', 'gene_source', 'gene_biotype', 'gene_length', 'gene_coding_length', 'Approved symbol', 'Approved name', 'Status', 'Previous symbols', 'Alias symbols', 'gene_include', 'n_cells'
    # uns: 'Broad cell type (numbers)_colors', 'Broad cell type numbers_colors', 'Broad cell type_colors', 'Broad cell type_logregcv_vae_colors', 'Broad cell type_sizes', 'Granular cell type_colors', 'Participant ID_colors', 'Sex_colors', 'Tissue composition_colors', 'Tissue_colors', "dendrogram_['Broad cell type']", 'leiden', 'leiden_colors', 'leiden_sub_colors', 'neighbors', 'paga', 'prep_colors', 'tissue_colors', 'umap'
    # obsm: 'X_pca', 'X_umap', 'X_umap_tissue', 'X_vae_mean', 'X_vae_mean_tissue', 'X_vae_samples', 'X_vae_var'
    # varm: 'spring_leiden_sub'
    # layers: 'counts'
    # obsp: 'connectivities', 'distances'

x.obs.to_csv("snRNA_GTEx_V9_obs.csv") #snRNA_GTEx_V9_obs.csv; 209,126 cells

x.var.to_csv("snRNA_GTEx_V9_var.csv") #snRNA_GTEx_V9_var.csv; 17,695 genes

x_df = pd.DataFrame(x.X.toarray())
x_df.to_csv("snRNA_GTEx_V9_values.csv") # 209,126 x 17695, df.to_csv('dfsavename.csv.gz', compression='gzip')

##Extract breast, lung, prostate tissue single cells
x_df = pd.DataFrame(x.X.toarray())
tissue="Prostate"#"Breast,Prostate,Lung"
x.obs["INDEX"]=list(np.arange(0, x.obs.shape[0], 1))
tissue_row_index=list(x.obs[x.obs["Tissue"]==tissue]["INDEX"])
tissue_cells_df = x_df.iloc[tissue_row_index]
#transpose to be a tall matrix
tissue_cells_df_t = tissue_cells_df.T

#change row names to genes name
tissue_cells_df_t.index=list(x.var.index)
#change columns names to be cells names
tissue_cells_df_t.columns=list(x.obs[x.obs["Tissue"]==tissue].index)
#add one column for ENSG names
tissue_cells_df_t["ENSG"]=list(x.var["gene_ids"])
#output to a gzip file
tissue_cells_df_t.to_csv("snRNA_GTEx_V9_values_"+tissue+".csv")