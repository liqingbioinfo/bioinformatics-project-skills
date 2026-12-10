# Generated from notebooks/03_transcriptomics_ai_demo.ipynb (outputs removed).
# Percent format: each '# %%' line starts a cell; run with `python <file>`.

# --- HPC header (added in the cleanup, not in the original notebook) -----------
# Compute nodes have no display, so figures are saved to $SPATIAL_OUT_DIR/figures
# instead of being shown.
import os as _os
from pathlib import Path as _Path
import matplotlib as _mpl
_mpl.use("Agg")
import matplotlib.pyplot as plt

_FIG_STEM = _Path(__file__).stem
_FIG_COUNT = [0]

def _save_figures_instead_of_show(*args, **kwargs):
    fig_dir = _Path(_os.environ.get("SPATIAL_OUT_DIR", "results")) / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    for num in plt.get_fignums():
        _FIG_COUNT[0] += 1
        plt.figure(num).savefig(fig_dir / f"{_FIG_STEM}_{_FIG_COUNT[0]:02d}.png",
                                dpi=150, bbox_inches="tight")
    plt.close("all")

plt.show = _save_figures_instead_of_show
# -------------------------------------------------------------------------------

# %% [markdown]
# # AI-Assisted Transcriptomic Analysis — Live Demo
#
# Run the **Setup** cell first (takes ~30-60s in Colab). After that, everything below is ready to demo:
#
# 1. **Figure Replication** — paste a photo of a published figure into the chat with Claude, describe `adata` (already loaded below), and paste the code Claude gives you into any open slot.
# 2. **Differential Expression & Enrichment** — pre-run examples, ready to riff on live.
# 3. **Clustering, Cell-Typing & Trajectory** — pre-run examples, ready to riff on live.
# 4. **Spatial Transcriptomics (Visium)** — a small real Visium dataset (`vdata`), with its own setup cell and open slots for live spatial figure replication.
#
# See the prompt cheat-sheet at the bottom for example asks.

# %%
# HPC setup (added in the cleanup): inputs and outputs come from environment variables.
# Set SPATIAL_DATA_DIR (where the input data lives) and SPATIAL_OUT_DIR (where results go).
import os
from pathlib import Path

DATA_DIR = Path(os.environ.get("SPATIAL_DATA_DIR", "data"))
OUT_DIR = Path(os.environ.get("SPATIAL_OUT_DIR", "results"))
OUT_DIR.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Setup (run this first)

# %%
# [HPC: packages come from environment.yml] !pip install -q scanpy leidenalg gseapy python-igraph

import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd

sc.settings.verbosity = 1
sc.settings.set_figure_params(dpi=80, facecolor='white')

# Load the classic 10x PBMC 3k single-cell dataset (built into scanpy)
adata = sc.datasets.pbmc3k()
adata.var_names_make_unique()

# Standard QC + preprocessing
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata.var['mt'] = adata.var_names.str.startswith('MT-')
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
adata = adata[adata.obs.pct_counts_mt < 20, :].copy()

adata.layers['counts'] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata

sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
adata = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata, max_value=10)

sc.tl.pca(adata, svd_solver='arpack')
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
sc.tl.leiden(adata, resolution=0.5)
sc.tl.umap(adata)

print(adata)
print('\nClusters:', adata.obs['leiden'].value_counts().to_dict())

# %% [markdown]
# ---
# ## Section 1 — Figure Replication (live)
#
# **How to use:** show Claude a photo of the target figure from a paper, tell it you have `adata` (an AnnData object, log-normalized, with `adata.obs['leiden']` clusters and a UMAP already computed at `adata.obsm['X_umap']`, raw log-normalized expression in `adata.raw`). Paste the code it gives you into the next open slot below and run it. Each slot is a plain, empty landing spot — not tied to any particular figure type — so whatever kind of figure you're shown, the generated code can go in the next one and just work.

# %% [markdown]
# ### Figure replication — slot 1

# %%
# Paste generated code here

# %% [markdown]
# ### Figure replication — slot 2

# %%
# Paste generated code here

# %% [markdown]
# ### Figure replication — slot 3

# %%
# Paste generated code here

# %% [markdown]
# ### Figure replication — slot 4

# %%
# Paste generated code here

# %% [markdown]
# ### Figure replication — slot 5

# %%
# Paste generated code here

# %% [markdown]
# ---
# ## Section 2 — Differential Expression & Enrichment
#
# Pre-run example: marker genes per cluster (stand-in for a DE comparison), a volcano-style plot, and a gene-set enrichment call. Ask Claude to adapt or restyle any of these live.

# %%
# Rank marker genes per cluster (Wilcoxon test) — the scRNA-seq analog of a DE comparison
sc.tl.rank_genes_groups(adata, groupby='leiden', method='wilcoxon')
sc.pl.rank_genes_groups(adata, n_genes=15, sharey=False)

# %%
# Volcano-style plot for one cluster vs. rest
cluster_of_interest = '0'
result = adata.uns['rank_genes_groups']
de_df = pd.DataFrame({
    'gene': result['names'][cluster_of_interest],
    'logfoldchange': result['logfoldchanges'][cluster_of_interest],
    'pval_adj': result['pvals_adj'][cluster_of_interest],
})
de_df['neg_log10_padj'] = -np.log10(de_df['pval_adj'].clip(lower=1e-300))

plt.figure(figsize=(6, 5))
sns.scatterplot(data=de_df, x='logfoldchange', y='neg_log10_padj', s=15, alpha=0.6)
plt.axhline(-np.log10(0.05), color='grey', linestyle='--', linewidth=1)
plt.axvline(1, color='grey', linestyle='--', linewidth=1)
plt.axvline(-1, color='grey', linestyle='--', linewidth=1)
plt.xlabel('log fold change')
plt.ylabel('-log10(adjusted p-value)')
plt.title(f'Cluster {cluster_of_interest} vs. rest')
plt.tight_layout()
plt.show()

# %%
# Gene-set enrichment on the top marker genes for one cluster (requires internet access in Colab)
import gseapy as gp

top_genes = de_df.sort_values('pval_adj').head(50)['gene'].tolist()

try:
    enrich = gp.enrichr(
        gene_list=top_genes,
        gene_sets=['GO_Biological_Process_2021'],
        organism='human',
        outdir=None,
    )
    top = enrich.results.sort_values('Adjusted P-value').head(10)
    print(top.to_string())
    top.to_csv(OUT_DIR / 'enrichr_GO_BP_top10.csv', index=False)
except Exception as e:
    print('Enrichment call failed (likely no internet access in this environment):', e)

# %%
# Open slot: ask Claude to adapt/restyle a DE or enrichment plot live

# %% [markdown]
# ---
# ## Section 3 — Clustering, Cell-Typing & Trajectory
#
# Pre-run example: UMAP with clusters, a marker-gene lookup for cell-type annotation, and a PAGA trajectory plot.

# %%
sc.pl.umap(adata, color='leiden', legend_loc='on data', title='PBMC clusters (Leiden)')

# %%
# Classic PBMC marker genes — useful for AI-assisted cell-type annotation of the clusters above
marker_genes = {
    'CD4 T cells': ['IL7R', 'CD3D'],
    'CD8 T cells': ['CD8A', 'CD3D'],
    'B cells': ['MS4A1', 'CD79A'],
    'NK cells': ['GNLY', 'NKG7'],
    'Monocytes (CD14)': ['CD14', 'LYZ'],
    'Monocytes (FCGR3A)': ['FCGR3A', 'MS4A7'],
    'Dendritic cells': ['FCER1A', 'CST3'],
    'Platelets': ['PPBP'],
}

flat_markers = [g for genes in marker_genes.values() for g in genes if g in adata.raw.var_names]
sc.pl.dotplot(adata, flat_markers, groupby='leiden', use_raw=True)

# %%
# Open slot: paste marker output here and ask Claude to propose cell-type labels per cluster

# %%
# Trajectory inference (PAGA)
sc.tl.paga(adata, groups='leiden')
sc.pl.paga(adata, plot=True)
sc.tl.draw_graph(adata, init_pos='paga')
sc.pl.draw_graph(adata, color='leiden', legend_loc='on data', title='Force-directed graph (PAGA-initialized)')

# %%
# Open slot: ask Claude to restyle the trajectory plot or interpret it live

# %% [markdown]
# ---
# ## Prompt cheat-sheet
#
# Paste these into the chat with Claude:
#
# 1. *"Here's a figure from a paper [attach photo]. I have `adata`, an AnnData object, log-normalized, with `adata.obs['leiden']` clusters and UMAP coords in `adata.obsm['X_umap']`. Write matplotlib/seaborn code to replicate this figure using my data."*
# 2. *"Make the dot size scale with -log10(adjusted p-value) and color by log fold change, like a volcano plot."*
# 3. *"Here are the top marker genes for cluster 2: [paste list]. Based on known PBMC marker genes, what cell type does this look like?"*
# 4. *"Restyle this UMAP to match the color palette and legend placement in the photo I sent."*
# 5. *"Explain what this PAGA trajectory plot is showing, in plain language, for someone unfamiliar with trajectory inference."*
# 6. *"Here's a spatial figure from a paper [attach photo]. I have `vdata`, a Visium AnnData object, with spot coordinates in `vdata.obsm['spatial']`, the H&E image in `vdata.uns['spatial']`, and clusters in `vdata.obs['leiden']`. Write code to replicate this figure using my data."*

# %% [markdown]
# ### Visium setup (run this once for Section 4)

# %%
# Load a small public 10x Visium spatial dataset (downloads on first run)
vdata = sc.datasets.visium_sge(sample_id='V1_Breast_Cancer_Block_A_Section_1')
vdata.var_names_make_unique()

# Standard QC + preprocessing (same pattern as the PBMC data above)
sc.pp.filter_cells(vdata, min_counts=500)
sc.pp.filter_genes(vdata, min_cells=3)
vdata.var['mt'] = vdata.var_names.str.startswith('MT-')
sc.pp.calculate_qc_metrics(vdata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
vdata = vdata[vdata.obs.pct_counts_mt < 20, :].copy()

vdata.layers['counts'] = vdata.X.copy()
sc.pp.normalize_total(vdata, target_sum=1e4)
sc.pp.log1p(vdata)
vdata.raw = vdata

sc.pp.highly_variable_genes(vdata, flavor='seurat', n_top_genes=2000)
vdata_hvg = vdata[:, vdata.var.highly_variable].copy()
sc.pp.scale(vdata_hvg, max_value=10)

sc.tl.pca(vdata_hvg, svd_solver='arpack')
sc.pp.neighbors(vdata_hvg, n_neighbors=10, n_pcs=30)
sc.tl.leiden(vdata_hvg, resolution=0.5)

# Carry clusters + PCA/UMAP back onto the full (non-HVG-subset) object used for spatial plotting
vdata.obs['leiden'] = vdata_hvg.obs['leiden']
vdata.obsm['X_pca'] = vdata_hvg.obsm['X_pca']

print(vdata)
print('\nSpots per cluster:', vdata.obs['leiden'].value_counts().to_dict())

# Baseline spatial plot: clusters overlaid on the H&E tissue image
sc.pl.spatial(vdata, color='leiden', img_key='hires', title='Visium spots by cluster')

# %% [markdown]
# **How to use:** show Claude a photo of a spatial figure from a paper (e.g. a gene expression heatmap over tissue, a spatial cluster map, a spot-neighborhood/niche plot), tell it you have `vdata` (structure described above), and paste the generated code into the next open slot. Same rule as Section 1 — the slots are generic, not tied to a figure type.

# %% [markdown]
# #### Visium figure replication — slot 1

# %%
# Visium figure replication — slot 1

# %% [markdown]
# #### Visium figure replication — slot 2

# %%
# Figure replication

# %% [markdown]
# #### Visium figure replication — slot 3

# %%
# Figure replication

# %% [markdown]
# ---
# ## Prompt cheat-sheet
#
# Paste these into the chat with Claude:
#
# 1. *"Here's a figure from a paper [attach photo]. I have `adata`, an AnnData object, log-normalized, with `adata.obs['leiden']` clusters and UMAP coords in `adata.obsm['X_umap']`. Write matplotlib/seaborn code to replicate this figure using my data."*
# 2. *"Make the dot size scale with -log10(adjusted p-value) and color by log fold change, like a volcano plot."*
# 3. *"Here are the top marker genes for cluster 2: [paste list]. Based on known PBMC marker genes, what cell type does this look like?"*
# 4. *"Restyle this UMAP to match the color palette and legend placement in the photo I sent."*
# 5. *"Explain what this PAGA trajectory plot is showing, in plain language, for someone unfamiliar with trajectory inference."*


# --- HPC footer: save any figure that was never passed to plt.show() ---------
_save_figures_instead_of_show()

