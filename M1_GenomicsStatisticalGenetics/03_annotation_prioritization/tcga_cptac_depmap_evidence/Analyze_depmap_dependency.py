"""Run with Python 3 and pandas. List one gene symbol per line in genes.txt."""
from pathlib import Path
import pandas as pd

here = Path(__file__).resolve().parent
data = here / "inputs/DepMap_26Q1"
genes = (here / "genes.txt").read_text(encoding="utf-8-sig").split()

# Project symbols that have different names in DepMap 26Q1.
aliases = {
    "ATP5SL": "DMAC2", "C11orf53": "POU2AF2", "C11orf88": "HOATZ", "C14orf166": "RTRAF",
    "CCDC129": "ITPRID1", "COLCA2": "POU2AF3", "FAM166A": "CIMIP2A", "FAM69A": "DIPK1A",
    "KDELC2": "POGLUT3", "LEXM": "CIMAP2", "LINC01125": "C2orf92", "LRMP": "IRAG2",
    "MESDC2": "MESD", "TMEM110": "STIMATE", "TMEM8A": "PGAP6", "WDR78": "DNAI4",
}
symbols = [aliases.get(g, g) for g in genes]

# Select colorectal adenocarcinoma cell lines and read only the requested genes.
models = pd.read_csv(data / "Model.csv").set_index("ModelID")
lines = models.query("OncotreePrimaryDisease == 'Colorectal Adenocarcinoma' and ModelType == 'Cell Line'")
wanted = set(symbols) | {"Unnamed: 0"}  # The first column holds the model IDs.
effects = pd.read_csv(data / "CRISPRGeneEffect.csv", index_col=0, float_precision="round_trip",
                      usecols=lambda name: name.split(" (")[0] in wanted)
effects.columns = effects.columns.str.split(" (", regex=False).str[0]
scores = effects.loc[effects.index.intersection(lines.index)].T.reindex(symbols)
scores.index = pd.Index(genes, name="Gene")
scores.columns.name = "depmap_id"

# Keep all genes, including those with no measurements.
summary = pd.DataFrame({"DepMap_symbol": symbols, "n_lines": scores.count(axis=1)})
summary["mean"] = scores.mean(axis=1)
summary["median"] = scores.median(axis=1)
summary["fraction_below_-0.5"] = (scores < -0.5).sum(axis=1) / summary.n_lines
eligible = summary.n_lines > 30
dependent = eligible & (summary["median"] < -0.5)
summary["classification"] = "insufficient lines"
summary.loc[eligible, "classification"] = "not dependent"
summary.loc[dependent, "classification"] = "dependent"
summary.loc[dependent & (summary["fraction_below_-0.5"] >= 0.90), "classification"] = "pan-essential"
summary.join(scores).to_csv(here / "DepMap_results.csv", na_rep="NA")

# One row per measured gene and cell line.
long = scores.melt(ignore_index=False, value_name="gene_effect").dropna().reset_index()
long.insert(2, "cell_line", long.depmap_id.map(lines.CellLineName))
long.to_csv(here / "DepMap_per_cell_line.csv", index=False)
