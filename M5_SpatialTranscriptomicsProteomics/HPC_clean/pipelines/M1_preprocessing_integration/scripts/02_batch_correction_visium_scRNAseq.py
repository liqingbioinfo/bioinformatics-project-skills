# Generated from notebooks/02_batch_correction_visium_scRNAseq.ipynb (outputs removed).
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
# # Batch correction for Visium and scRNA-seq data
#
# When you combine multiple samples such as different capture areas, different donors, different sequencing runs, or different technologies, the resulting clusters often separate by *sample* instead of by *biology*. This is a **batch effect**: a technical source of variation that is entangled with the signal you actually care about. Before you can jointly cluster, annotate, or compare samples, you usually need to correct for it.
#
# This notebook walks through **visualizing the batch effect → correcting it → re-visualizing → checking** in two different contexts:
#
# - **Part A:** batch correction across **five scRNA-seq datasets** (dissociated single cells, different studies/technologies)
# - **Part B:** batch correction across **two Visium sections** (spot-based spatial data, same tissue block but different capture areas)
#
# How to use this Google Colab
#
# - Select Python as the programming language: Click "Runtime -> Change runtime type", then ensure "Runtime type" is set to "Python". There could be resource usage [limitations](https://research.google.com/colaboratory/faq.html#usage-limits).
# - Click the "Connect" button on the top-right corner. Now, you are ready to run the tutorial.
# - The notebook uses public datasets by default. Each data-loading section also explains how to swap in your own data.

# %%
# HPC setup (added in the cleanup): inputs and outputs come from environment variables.
# Set SPATIAL_DATA_DIR (where the input data lives) and SPATIAL_OUT_DIR (where results go).
import os
from pathlib import Path

DATA_DIR = Path(os.environ.get("SPATIAL_DATA_DIR", "data"))
OUT_DIR = Path(os.environ.get("SPATIAL_OUT_DIR", "results"))
OUT_DIR.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# # **1. Install and import packages**

# %% [markdown]
# We use the `scanpy`/`squidpy` (scverse) ecosystem plus two batch-correction packages: [`harmonypy`](https://github.com/slowkow/harmonypy) (a fast, PCA-space correction method) and [`scanorama`](https://github.com/brianhie/scanorama) (a panel-matching method based on mutual nearest neighbors). We will apply both to each dataset so we can compare them side by side.

# %%
# Install required python packages (takes ~1-2 min)
# '!' is used when using bash command instead of python in this Colab notebook
# [HPC: packages come from environment.yml] !uv pip install scanpy==1.11.2 squidpy==1.6.5 harmonypy==0.0.10 scanorama==1.7.4 igraph==0.11.8 leidenalg==0.10.2

# import the python packages
import scanpy as sc
import squidpy as sq
import anndata as ad
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scanorama
import warnings
import gc

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1

# %% [markdown]
# # **2. Part A: Batch correction for scRNA-seq data**

# %% [markdown]
# ## 2.1 Load a multi-batch scRNA-seq dataset
#
# We use the human **pancreas** dataset that has become a standard benchmark for scRNA-seq batch correction (used in the original Harmony and Scanorama papers). It combines ~14,700 cells from **5 independent studies**, several using different sequencing technologies (inDrop, CEL-Seq2, SMART-Seq2, Fluidigm C1), and comes with annotated cell type labels so we can check that correction removes the *study* signal while preserving the *cell type* signal.

# %%
# Download the pancreas multi-batch benchmark dataset (~200 MB, takes ~1 min)
# [HPC: fetched by download_data.sh, not run in the job] !wget -nc https://ndownloader.figshare.com/files/24539828 -O pancreas.h5ad

# %%
# Load the dataset
adata_sc = sc.read_h5ad(DATA_DIR / "pancreas.h5ad")

# This file's batch/technology column is called "tech" (not "batch"); alias it so the
# rest of this notebook can use a consistent "batch" key for every integration method
adata_sc.obs["batch"] = adata_sc.obs["tech"].astype("category")

# Take a look at the AnnData object
adata_sc

# %% [markdown]
# **Using your own data:** replace the two cells above with a load of your own per-sample files (e.g. `sc.read_10x_mtx()` or `sc.read_h5ad()` for each sample), then combine them with:
#
# ```python
# adata_sc = ad.concat(
#     {"sample1": adata1, "sample2": adata2, "sample3": adata3},
#     label="batch",
#     index_unique="-",
# )
# ```
#
# Keep the resulting batch column name (`"batch"` here) consistent — it is what we pass to Harmony and Scanorama below.

# %% [markdown]
# ## 2.2 Standard preprocessing
#
# As with any scRNA-seq dataset, we start with the usual QC and normalization steps before looking for batch effects.

# %%
# Basic QC filtering
sc.pp.filter_cells(adata_sc, min_genes=200)
sc.pp.filter_genes(adata_sc, min_cells=3)

adata_sc

# %%
# This dataset ships already log-normalized (adata_sc.X is log1p-normalized counts;
# raw counts live in adata_sc.layers["counts"] and size factors in adata_sc.obs["size_factors"]),
# so we do NOT call normalize_total/log1p again here - just record it as "lognorm" for downstream steps.
# if normalization is needed refer back to the pre-processing tutorial
adata_sc.layers["lognorm"] = adata_sc.X.copy()

# Find highly variable genes and restrict to them for the batch-correction steps
sc.pp.highly_variable_genes(adata_sc, n_top_genes=2000, batch_key="batch")
adata_sc = adata_sc[:, adata_sc.var.highly_variable].copy()

# Scale and run PCA
sc.pp.scale(adata_sc, max_value=10)
sc.tl.pca(adata_sc, n_comps=30)

# %% [markdown]
# ## 2.3 Visualize the batch effect (before correction)
#
# We compute a neighbor graph and UMAP directly on the uncorrected PCA space, then color by `batch` (technical) and by `cell_type` (biological) side by side. If there is a strong batch effect, cells will cluster more by study than by cell type.

# %%
sc.pp.neighbors(adata_sc, use_rep="X_pca")
sc.tl.umap(adata_sc)
adata_sc.obsm["X_umap_uncorrected"] = adata_sc.obsm["X_umap"].copy()

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
sc.pl.embedding(adata_sc, basis="X_umap_uncorrected", color="batch", ax=axes[0], show=False, title="Uncorrected: colored by batch")
sc.pl.embedding(adata_sc, basis="X_umap_uncorrected", color="celltype", ax=axes[1], show=False, title="Uncorrected: colored by cell type")
plt.tight_layout()

# %% [markdown]
# ## 2.4 Batch correction with Harmony
#
# [Harmony](https://www.nature.com/articles/s41592-019-0619-0) iteratively adjusts the PCA embedding so that cells from different batches that are otherwise similar get pulled together, while trying to preserve genuine biological clusters. It operates directly on `X_pca` and is fast even for large datasets.

# %%
# Run Harmony on the existing PCA embedding (adds adata_sc.obsm["X_pca_harmony"])
sc.external.pp.harmony_integrate(adata_sc, key="batch")

# Recompute neighbors/UMAP on the Harmony-corrected embedding
sc.pp.neighbors(adata_sc, use_rep="X_pca_harmony")
sc.tl.umap(adata_sc)
adata_sc.obsm["X_umap_harmony"] = adata_sc.obsm["X_umap"].copy()

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
sc.pl.embedding(adata_sc, basis="X_umap_harmony", color="batch", ax=axes[0], show=False, title="Harmony: colored by batch")
sc.pl.embedding(adata_sc, basis="X_umap_harmony", color="celltype", ax=axes[1], show=False, title="Harmony: colored by cell type")
plt.tight_layout()

# %% [markdown]
# ## 2.5 Batch correction with Scanorama
#
# [Scanorama](https://www.nature.com/articles/s41587-019-0113-3) finds mutual nearest neighbors between pairs of batches and uses them to compute a batch-corrected low-dimensional embedding, without assuming all batches share every cell type. It scales well to many batches with only partial overlap in composition.

# %%
# Scanorama needs the batches as a list of AnnData objects with a shared var (gene) set
batch_cats = adata_sc.obs["batch"].cat.categories
adata_list = [adata_sc[adata_sc.obs["batch"] == b].copy() for b in batch_cats]

scanorama.integrate_scanpy(adata_list, dimred=30)

# Stitch the per-batch Scanorama embeddings back into one array in the original cell order
adata_sc.obsm["X_scanorama"] = np.zeros((adata_sc.n_obs, 30))
for b, ad_b in zip(batch_cats, adata_list):
    adata_sc.obsm["X_scanorama"][adata_sc.obs["batch"] == b] = ad_b.obsm["X_scanorama"]

# Recompute neighbors/UMAP on the Scanorama-corrected embedding
sc.pp.neighbors(adata_sc, use_rep="X_scanorama")
sc.tl.umap(adata_sc)
adata_sc.obsm["X_umap_scanorama"] = adata_sc.obsm["X_umap"].copy()

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
sc.pl.embedding(adata_sc, basis="X_umap_scanorama", color="batch", ax=axes[0], show=False, title="Scanorama: colored by batch")
sc.pl.embedding(adata_sc, basis="X_umap_scanorama", color="celltype", ax=axes[1], show=False, title="Scanorama: colored by cell type")
plt.tight_layout()

# %% [markdown]
# ## 2.6 Compare Harmony vs. Scanorama
#
# We now put all three embeddings (uncorrected, Harmony, Scanorama) side by side, colored by batch. A good correction mixes the batch colors within each cluster while keeping the cell-type panel below cleanly separated.

# %%
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
for ax, basis, title in zip(
    axes,
    ["X_umap_uncorrected", "X_umap_harmony", "X_umap_scanorama"],
    ["Uncorrected", "Harmony", "Scanorama"],
):
    sc.pl.embedding(adata_sc, basis=basis, color="batch", ax=ax, show=False, title=title)
plt.tight_layout()

# %%
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
for ax, basis, title in zip(
    axes,
    ["X_umap_uncorrected", "X_umap_harmony", "X_umap_scanorama"],
    ["Uncorrected", "Harmony", "Scanorama"],
):
    sc.pl.embedding(adata_sc, basis=basis, color="celltype", ax=ax, show=False, title=title)
plt.tight_layout()

# %%
# A simple quantitative check: cluster each embedding, then look at how evenly
# each cluster is composed of the different batches. A well-mixed cluster should contain
# cells from most/all batches roughly in proportion to their overall abundance.
sc.pp.neighbors(adata_sc, use_rep="X_pca_harmony")
sc.tl.leiden(adata_sc, key_added="leiden_harmony", flavor="igraph", n_iterations=-1, resolution=0.5)

crosstab = pd.crosstab(adata_sc.obs["leiden_harmony"], adata_sc.obs["batch"], normalize="index")
crosstab.round(2)

# %%
# Free memory before moving on to the Visium section, only necessary in colab
del adata_list
del adata_sc
gc.collect()

# %% [markdown]
# # **3. Part B: Batch correction for Visium data**

# %% [markdown]
# ## 3.1 Load two Visium sections
#
# We use two serial sections from the same public 10x Genomics **human breast cancer** block (`V1_Breast_Cancer_Block_A_Section_1` and `_Section_2`). Because these are different capture areas processed on different slides, they still show a real batch effect even though the underlying tissue block is the same — a useful, relatively "easy" case to build intuition before tackling batches from different patients or platforms.

# %%
# Download both Visium sections (~1-2 min combined)
adata_v1 = sq.datasets.visium("V1_Breast_Cancer_Block_A_Section_1")
adata_v2 = sq.datasets.visium("V1_Breast_Cancer_Block_A_Section_2")

adata_v1.var_names_make_unique()
adata_v2.var_names_make_unique()

# %%
# Combine the two sections into one AnnData, keeping a "batch" column and each
# section's own spatial coordinates/image under its own library_id
adata_vis = ad.concat(
    {"section_1": adata_v1, "section_2": adata_v2},
    label="batch",
    uns_merge="unique",
    index_unique="-",
)
adata_vis.obs["batch"] = adata_vis.obs["batch"].astype("category")

# ad.concat keeps each section's original library_id key in .uns["spatial"]
# (Ex. "V1_Breast_Cancer_Block_A_Section_1"); rebuild it keyed by our own
# "section_1"/"section_2" labels so sc.pl.spatial(..., library_id=...) below can find them
adata_vis.uns["spatial"] = {
    "section_1": adata_v1.uns["spatial"][next(iter(adata_v1.uns["spatial"]))],
    "section_2": adata_v2.uns["spatial"][next(iter(adata_v2.uns["spatial"]))],
}

adata_vis

# %% [markdown]
# **Using your own data:** replace the two cells above with `sc.read_visium("path/to/spaceranger_outs/")` (or `spatialdata_io.visium()` if you want a full `SpatialData` object) for each of your Visium samples, then combine them the same way with `ad.concat(..., label="batch")`.

# %% [markdown]
# ## 3.2 Standard preprocessing
#
# Spots aggregate many cells each, so count thresholds for Visium are usually higher than for single-cell or single-molecule (Xenium) data. We plot the count distribution first to choose a sensible cutoff.

# %%
sc.pp.calculate_qc_metrics(adata_vis, inplace=True, percent_top=None)

fig = plt.hist(adata_vis.obs["total_counts"], bins=100)
plt.axvline(x=500, color="r", linestyle="--")
plt.xlabel("Total counts per spot")
plt.ylabel("Number of spots")

# %%
# Filter low-count spots and rarely-detected genes
sc.pp.filter_cells(adata_vis, min_counts=500)
sc.pp.filter_genes(adata_vis, min_cells=10)

# Normalize, log-transform, find HVGs, scale, and run PCA
sc.pp.normalize_total(adata_vis, target_sum=1e4)
sc.pp.log1p(adata_vis)
sc.pp.highly_variable_genes(adata_vis, n_top_genes=2000, batch_key="batch")
adata_vis = adata_vis[:, adata_vis.var.highly_variable].copy()
sc.pp.scale(adata_vis, max_value=10)
sc.tl.pca(adata_vis, n_comps=30)

# %% [markdown]
# ## 3.3 Visualize the batch effect
#
# As before, we look at the uncorrected UMAP colored by batch. For Visium we also plot each section spatially side by side, so we can connect any UMAP separation back to the physical slide.

# %%
sc.pp.neighbors(adata_vis, use_rep="X_pca")
sc.tl.umap(adata_vis)
adata_vis.obsm["X_umap_uncorrected"] = adata_vis.obsm["X_umap"].copy()

sc.pl.embedding(adata_vis, basis="X_umap_uncorrected", color="batch", title="Uncorrected: colored by section")

# %%
fig, axes = plt.subplots(1, 2, figsize=(10, 5))
for ax, lib in zip(axes, ["section_1", "section_2"]):
    sc.pl.spatial(
        adata_vis[adata_vis.obs["batch"] == lib],
        color="total_counts",
        library_id=lib,
        ax=ax,
        show=False,
        title=lib,
    )
plt.tight_layout()

# %% [markdown]
# ## 3.4 Batch correction with Harmony

# %%
sc.external.pp.harmony_integrate(adata_vis, key="batch")

sc.pp.neighbors(adata_vis, use_rep="X_pca_harmony")
sc.tl.umap(adata_vis)
adata_vis.obsm["X_umap_harmony"] = adata_vis.obsm["X_umap"].copy()

sc.pl.embedding(adata_vis, basis="X_umap_harmony", color="batch", title="Harmony: colored by section")

# %% [markdown]
# ## 3.5 Batch correction with Scanorama

# %%
batch_cats_vis = adata_vis.obs["batch"].cat.categories
adata_list_vis = [adata_vis[adata_vis.obs["batch"] == b].copy() for b in batch_cats_vis]

scanorama.integrate_scanpy(adata_list_vis, dimred=30)

adata_vis.obsm["X_scanorama"] = np.zeros((adata_vis.n_obs, 30))
for b, ad_b in zip(batch_cats_vis, adata_list_vis):
    adata_vis.obsm["X_scanorama"][adata_vis.obs["batch"] == b] = ad_b.obsm["X_scanorama"]

sc.pp.neighbors(adata_vis, use_rep="X_scanorama")
sc.tl.umap(adata_vis)
adata_vis.obsm["X_umap_scanorama"] = adata_vis.obsm["X_umap"].copy()

sc.pl.embedding(adata_vis, basis="X_umap_scanorama", color="batch", title="Scanorama: colored by section")

# %% [markdown]
# ## 3.6 Compare methods, and check agreement back in space

# %%
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
for ax, basis, title in zip(
    axes,
    ["X_umap_uncorrected", "X_umap_harmony", "X_umap_scanorama"],
    ["Uncorrected", "Harmony", "Scanorama"],
):
    sc.pl.embedding(adata_vis, basis=basis, color="batch", ax=ax, show=False, title=title)
plt.tight_layout()

# %%
# Cluster the Harmony-corrected embedding and check that both sections agree on the same
# tissue regions once they are plotted back in physical space
sc.pp.neighbors(adata_vis, use_rep="X_pca_harmony")
sc.tl.leiden(adata_vis, key_added="leiden_harmony", flavor="igraph", n_iterations=-1, resolution=0.5)

fig, axes = plt.subplots(1, 2, figsize=(10, 5))
for ax, lib in zip(axes, ["section_1", "section_2"]):
    sc.pl.spatial(
        adata_vis[adata_vis.obs["batch"] == lib],
        color="leiden_harmony",
        library_id=lib,
        ax=ax,
        show=False,
        title=lib,
    )
plt.tight_layout()

# %% [markdown]
# # **4. Wrap-up**
#
# Harmony is fast and works directly in PCA space, which makes it a good default; Scanorama's mutual-nearest-neighbor matching can be more robust when batches don't all share the same cell types or tissue regions. Both are complementary to graph-based methods like BBKNN and deep generative methods like scVI, which are not covered here but are worth exploring if you need to integrate many batches or batches with very different compositions.
#
# For further reading: the [Scanpy integration tutorials](https://scanpy.readthedocs.io/en/stable/tutorials/basics/integrating-data-using-ingest.html), the [Harmony paper](https://www.nature.com/articles/s41592-019-0619-0), and the [Scanorama paper](https://www.nature.com/articles/s41587-019-0113-3).


# --- HPC footer: save any figure that was never passed to plt.show() ---------
_save_figures_instead_of_show()

