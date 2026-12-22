from pathlib import Path
import pandas as pd
from scipy.stats import ttest_1samp, false_discovery_control

here = Path(__file__).resolve().parent
raw = here.parents[1] / "data/raw"
genes = (here / "genes.txt").read_text().splitlines()
xwas = pd.read_csv(here / "xWAS.csv").query("selected == True").set_index("Gene")

# CPTAC-COAD log2 abundance. Average proteins with the same gene symbol.
samples = pd.read_excel(raw / "CPTAC_samples.xlsx").set_index("Label")["Sample Code"]
data = pd.read_csv(raw / "CPTAC_COAD.gz", sep="\t")
protein = data[samples.index].rename(columns=samples)
protein = protein.groupby(data.Index.str.split("|", regex=False).str[6]).mean()

# C and N mark tumor and normal samples from the same participant.
tumor = protein.filter(regex="^C").rename(columns=lambda s: s[1:])
normal = protein.filter(regex="^N").rename(columns=lambda s: s[1:])

# Test paired differences and correct across the entire dataset (Benjamini-Hochberg).
diff = tumor.subtract(normal).dropna(axis=1, how="all")
de = pd.DataFrame({"pairs": diff.count(axis=1), "mean_log2_change": diff.mean(axis=1)})
valid = diff[de.pairs >= 2]
de.loc[valid.index, "p"] = ttest_1samp(valid, 0, axis=1, nan_policy="omit").pvalue
tested = de.p.dropna()
de.loc[tested.index, "FDR"] = false_discovery_control(tested)

# Keep every requested gene. Missing values mean the comparison was unavailable.
out = de.reindex(genes).join(xwas)
out["significant"] = out.FDR.lt(0.05).where(out.FDR.notna())
product = out.Z * out.mean_log2_change
out["same_direction"] = product.gt(0).where(product.notna() & product.ne(0))
comparable = out.FDR.notna() & out.same_direction.notna()
out["support"] = ((out.FDR < 0.05) & (product > 0)).where(comparable)
out.to_csv(here / "CPTAC_results.csv", index_label="Gene", na_rep="NA")
