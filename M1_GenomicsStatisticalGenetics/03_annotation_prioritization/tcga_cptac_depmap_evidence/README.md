# Functional annotation of 295 colorectal adenoma candidate genes

Start with [Gene_annotation_summary.csv](Gene_annotation_summary.csv). Each row represents one gene from [genes.txt](genes.txt). The table combines inherited risk associations with RNA and protein differences in colon cancer and CRISPR gene effects in colorectal adenocarcinoma cell lines. The cancer datasets provide supporting evidence for adenoma candidates. They do not establish causality or measure expression in adenomas.

## Datasets and versions

| Source | Version used | Data included |
|---|---|---|
| CRA discovery | [Gene union worksheet](../../results/xWAS/CRA_leadvar_xQTL_xWAS_overlap.xlsx) and [xWAS results](../../results/xWAS/CRA_xWAS_results.md) | 187 lead-variant xQTL genes and 196 xWAS genes, with 88 shared. The union contains 295 unique symbols. |
| [TCGA-COAD](https://portal.gdc.cancer.gov/projects/TCGA-COAD) | [GDC Data Release 46.0](https://docs.gdc.cancer.gov/Data/Release_Notes/Data_Release_Notes/), August 10, 2026. STAR Counts, GENCODE v36 | 458 primary tumor profiles and 41 solid tissue normal profiles from 458 donors. All 522 input file IDs and MD5 checksums matched the release catalogue. |
| CPTAC-COAD | University of Michigan prospective colon proteomics, [Zenodo record 8394329](https://doi.org/10.5281/zenodo.8394329), May 4, 2023 | Up to 96 matched tumor and adjacent normal pairs. The archive provides no numbered release. The record and file checksums below identify the data used. |
| DepMap | **DepMap Public 26Q1**. [Original CSVs archived by Open Targets 26.09](https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/input/target/gene-essentiality/depmap/) | 95 colorectal adenocarcinoma cell lines in Model.csv, 63 with CRISPR gene effects. The analysis reads the original CSVs directly. 26.09 identifies the archive release. |

## Reading the summary

| Column | Interpretation |
|---|---|
| `Gene` | Original project gene symbol, preserved even when the source uses a newer name. |
| `xWAS_analysis`, `xWAS_Z` | Selected molecular analysis and its signed association Z score. The 99 xQTL-only genes have no xWAS direction. |
| `TCGA_*`, `CPTAC_*`, `TCGA_paired_*` | Primary RNA analysis, paired protein analysis and paired RNA sensitivity analysis, respectively. |
| `*_log2FC` | Tumor relative to normal. Positive values mean higher abundance in tumors. TCGA uses the DESeq2 coefficient. CPTAC uses the mean paired difference in log2 abundance. |
| `*_FDR` | Benjamini–Hochberg adjusted P value across eligible genes or proteins in that analysis, calculated before selecting the 295 candidates. |
| `*_same_direction` | True when Z and log2FC have the same nonzero sign, regardless of significance. |
| `*_support` | True when directions agree **and FDR < 0.05**. There is no minimum absolute log2FC. |
| `DepMap_median_gene_effect`, `DepMap_n_lines` | Median CRISPR gene effect and number of cell lines with a score. More negative values indicate stronger dependency. |

**NA means unavailable.** A missing Z score, a missing or zero effect direction, or an unavailable FDR precludes a support call. False means the comparison was possible and did not meet both criteria. A DepMap count of zero means no scores were available.

## Results for this gene list

| Analysis | With FDR | FDR < 0.05 | With a support call | Supported |
|---|---:|---:|---:|---:|
| [TCGA primary](TCGA_results.csv) | 294 | 219 | 196 | 79 |
| [TCGA paired](TCGA_paired_results.csv) | 292 | 205 | 195 | 74 |
| [CPTAC](CPTAC_results.csv) | 134 | 86 | 89 | 25 |

Twelve genes met the support criteria in both primary TCGA and CPTAC. [DepMap_results.csv](DepMap_results.csv) contains scores for 240 genes and retains the other 55 with missing values. [DepMap_per_cell_line.csv](DepMap_per_cell_line.csv) contains 14,808 measured gene–cell-line pairs. Of 237 genes with more than 30 measurements, 20 met the dependency threshold, including 10 classified as pan-essential within this panel.

## Analysis details

### Selecting one xWAS direction per gene

[xWAS.csv](xWAS.csv) contains 375 Bonferroni-significant feature–GWAS rows from the project's EUR and multi-ancestry (ALL) Cauchy meta-analysis files. For each gene, the row with the smallest `META_P` has `selected=True`. The Z score comes from the reference cohort identified by `P driven` (VUMC or GTEx). The combined P value itself has no sign.

The selected associations comprise 145 TWAS, 27 APAWAS and 24 PWAS genes. Check `mixed_driver_signs` for opposing signs across significant rows and `opposite_reference_signs` for disagreement between VUMC and GTEx within a row. APAWAS measures alternative polyadenylation, so its sign has a different interpretation from total RNA or protein abundance. For comparisons within the same molecular trait, filter to TWAS for TCGA and PWAS for CPTAC.

### TCGA RNA expression

[TCGA.R](TCGA.R) reads untransformed, unstranded STAR gene counts. The [GDC manifest](../../data/raw/TCGA_GDC_files.csv) lists download URLs, sample barcodes, profile IDs and checksums. To reconstruct the matrix, retain ENSG rows and sum the unstranded counts by gene ID and donor–tissue profile. The analysis included 481 primary tumor files and 41 normal files. Repeated measurements within a donor and tissue were pooled. One recurrent tumor and one metastasis were excluded.

The primary DESeq2 model (`~ tissue`) uses all 499 profiles and treats them as independent. All 41 normal donors also contributed tumors, so the paired sensitivity model (`~ donor + tissue`) accounts for donor differences in those 82 profiles. The two analyses share samples.

Each model retains genes with at least 10 total reads in its own dataset and uses a two-sided Wald test with independent filtering at alpha 0.05. Five genome-wide fits failed to converge in the paired model after 1,000 iterations and were excluded from testing. All 295 candidates had nominal P values. Some adjusted P values are unavailable after filtering.

[gene_map.csv](../../data/raw/gene_map.csv) links project symbols to GDC GENCODE v36 IDs using stable Ensembl identifiers from GENCODE v26 and xWAS, with unique symbol matches where needed. The original IDs take precedence for AC058791.1 and AC159540.1 because their symbols refer to different loci in v36.

### CPTAC protein abundance

[CPTAC.py](CPTAC.py) maps sample labels to participant codes using the sample workbook and averages log2 abundance rows with the same gene symbol. It matches tumor (C) and normal (N) samples by participant and applies a two-sided paired t test to proteins with at least two complete pairs. The `pairs` column gives each protein's actual sample size. Candidate matching uses exact gene symbols.

### DepMap dependency

[Analyze_depmap_dependency.py](Analyze_depmap_dependency.py) selects `OncotreePrimaryDisease = Colorectal Adenocarcinoma` and `ModelType = Cell Line`, excluding organoids. It uses ModelID to match scores and translates 16 project symbols to DepMap names. The original matrix includes FAM83E, also called SACK1E.

A dependency requires more than 30 measured lines and a median gene effect below −0.5. The script labels a subset as pan-essential if at least 90% of their measured lines score below −0.5. This label applies only to the colorectal panel. These thresholds are project definitions, separate from the RNA and protein support criteria.

## Rerun the analyses

Keep the project directory structure. Run commands from `src/Genes_Func_Annotation`. The prepared local inputs allow offline analysis. Large raw files may be absent from a Git checkout.

| Script | Required inputs in addition to genes.txt |
|---|---|
| TCGA.R | `xWAS.csv` and `../../data/raw/` files `TCGA_COAD_raw_counts.tsv.gz` and `gene_map.csv` |
| CPTAC.py | `xWAS.csv` and `../../data/raw/` files [CPTAC_COAD.gz](https://zenodo.org/api/records/8394329/files/umich-coad-proteomics-Report_abundance_groupby=protein_protNorm=MD_gu=2.tsv.gz/content) and [CPTAC_samples.xlsx](https://zenodo.org/api/records/8394329/files/umich-coad-mapping-CRC_Prospective%20sample%20info.xlsx/content) |
| Analyze_depmap_dependency.py | `inputs/DepMap_26Q1/` files [CRISPRGeneEffect.csv](https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/input/target/gene-essentiality/depmap/CRISPRGeneEffect.csv) and [Model.csv](https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/input/target/gene-essentiality/depmap/Model.csv) |

The analysis used R 4.5.1 with DESeq2 1.50.2 and Python 3.12.14 with pandas 3.0.1, NumPy 2.3.5, SciPy 1.18.1 and openpyxl 3.1.5. TCGA.R also looks in `../../data/raw/Rlib` for the project R library. On a new machine, install DESeq2 via [Bioconductor](https://bioconductor.org/packages/DESeq2/) and the Python packages with pip.

```powershell
python -m pip install pandas==3.0.1 numpy==2.3.5 scipy==1.18.1 openpyxl==3.1.5
Rscript TCGA.R
python CPTAC.py
python Analyze_depmap_dependency.py
```

The three scripts overwrite their own CSVs. They do **not** refresh the combined summary. After rerunning them, paste this block into PowerShell from the same folder to rebuild the summary by gene symbol.

```powershell
@'
import pandas as pd
from pathlib import Path
genes = Path("genes.txt").read_text().splitlines()
x = pd.read_csv("xWAS.csv", float_precision="round_trip").query("selected == True").set_index("Gene")
out = x[["analysis", "Z"]].reindex(genes).add_prefix("xWAS_")
for name in ["TCGA", "CPTAC", "TCGA_paired"]:
    t = pd.read_csv(name + "_results.csv", index_col="Gene", float_precision="round_trip")
    t = t.rename(columns={"log2FoldChange": "log2FC", "mean_log2_change": "log2FC"})
    out = out.join(t[["log2FC", "FDR", "same_direction", "support"]].add_prefix(name + "_"), validate="1:1")
d = pd.read_csv("DepMap_results.csv", index_col="Gene", float_precision="round_trip")
out.insert(10, "DepMap_median_gene_effect", d["median"])
out.insert(11, "DepMap_n_lines", d["n_lines"])
out.to_csv("Gene_annotation_summary.csv", na_rep="NA")
'@ | python -
```

## Input checksums

| File | Algorithm | Digest |
|---|---|---|
| CPTAC_COAD.gz | MD5 | `4a93ce1dbe2b2aff738288e4ebca64aa` |
| CPTAC_samples.xlsx | MD5 | `8c42e1bdf4cc59d886bba1541c7640dc` |
| CRISPRGeneEffect.csv | SHA-1 | `cf44fb971f747c06760d3217d09649c74ccf6293` |
| Model.csv | SHA-1 | `82aaca5be13b4389d99c9f9fc29788d99c78bc0f` |

The [Open Targets release manifest](https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/release_data_integrity) lists the DepMap checksums. The [GDC file manifest](../../data/raw/TCGA_GDC_files.csv) provides the individual TCGA MD5 checksums.
