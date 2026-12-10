#!/usr/bin/env python3
"""
06b - Where the DTI model can and cannot be trusted, plus a network tractability score.

The cross-validated model is reliable for targets that already have some ligand evidence
(that is the regime it was validated in). For the 233 risk genes with no known ligand at
all, factorisation scores are uniformly low and should be treated as untrustworthy. What
CAN be said for those genes is how close they sit to the druggable proteome: genes whose
network neighbourhood is full of well-liganded proteins are the realistic entry points,
and that statement is testable.

Outputs
  results/dti_predictions_validated_regime.csv  - novel compounds for genes with ligands
  results/gene_tractability_score.csv           - network proximity to the drugged proteome
"""
import pandas as pd, numpy as np, json, pickle
import networkx as nx
from collections import defaultdict
from scipy.stats import mannwhitneyu

np.random.seed(8)
NPERM = 1000

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
ent2sym = {v: k for k, v in sym2ent.items()}
G = pickle.load(open("resources/ppi_graph.pkl", "rb"))
targ = pd.read_csv("resources/drugbank_targets.tsv", sep="\t")
drugs = pd.read_csv("resources/drugbank_drugs.tsv", sep="\t").set_index("drugbank_id")
pred = pd.read_csv("results/dti_predictions.csv")
drg = pd.read_csv("results/gene_druggability.csv")

# ------------------------------------------------------- validated-regime predictions
have_ligand = set(drg.loc[~drg["tier"].str.startswith("T4"), "gene"])
vr = pred[pred["gene"].isin(have_ligand) & (pred["n_known_drugs"] > 0)].copy()
vr = vr.sort_values(["gene", "dti_score"], ascending=[True, False])
vr.to_csv("results/dti_predictions_validated_regime.csv", index=False)
print(f"genes with existing ligand evidence: {len(have_ligand)}")
print(f"novel compound predictions in the validated regime: {len(vr)} rows for "
      f"{vr['gene'].nunique()} genes")
print("\nTop novel, approved-compound predictions for already-liganded risk genes:")
print(vr[vr["approved"]].nlargest(20, "dti_score")[
    ["gene", "twas_direction", "drug_name", "groups", "dti_score"]].to_string(index=False))

# ------------------------------------------------------- tractability by network
drugged = {}
for r in targ.itertuples(index=False):
    if isinstance(r.gene_symbol, str) and r.gene_symbol in sym2ent:
        e = sym2ent[r.gene_symbol]
        if e in G:
            drugged[e] = drugged.get(e, 0) + 1
# "well-drugged" proteome: proteins with at least 3 distinct DrugBank drugs
well = {e for e, n in drugged.items() if n >= 3}
approved_t = set()
for r in targ.itertuples(index=False):
    if isinstance(r.gene_symbol, str) and "approved" in str(drugs["groups"].get(r.drugbank_id, "")):
        e = sym2ent.get(r.gene_symbol)
        if e in G:
            approved_t.add(e)
print(f"\ndruggable proteome in network: {len(well)} multi-ligand proteins, "
      f"{len(approved_t)} targets of approved drugs")

nodes = sorted(G.nodes()); nidx = {n: i for i, n in enumerate(nodes)}
DIST = np.full((len(well), len(nodes)), np.inf, dtype=np.float32)
for i, e in enumerate(sorted(well)):
    for n, d in nx.single_source_shortest_path_length(G, e, cutoff=6).items():
        DIST[i, nidx[n]] = d
dmin = DIST.min(axis=0)

deg = dict(G.degree()); sorted_nodes = sorted(deg, key=lambda n: deg[n])
NBIN = 100
bins = defaultdict(list); node_bin = {}
for i, n in enumerate(sorted_nodes):
    b = i * NBIN // len(sorted_nodes)
    bins[b].append(nidx[n]); node_bin[n] = b
bins = {b: np.array(v) for b, v in bins.items()}
null_by_bin = {b: dmin[v][np.isfinite(dmin[v])] for b, v in bins.items()}

rows = []
gene_dir = risk.groupby("gene")["z_best"].mean()
gene_p = risk.groupby("gene")["p_best"].min()
gene_n = risk.groupby("gene")["cell_type"].size()
for g in sorted(risk["gene"].unique()):
    e = sym2ent.get(g)
    if e is None or e not in G:
        continue
    d = dmin[nidx[e]]
    if not np.isfinite(d):
        continue
    nb = null_by_bin[node_bin[e]]
    z = (d - nb.mean()) / (nb.std(ddof=1) + 1e-9)
    rows.append({"gene": g, "entrez": e,
                 "direction": "risk-increasing" if gene_dir[g] > 0 else "protective",
                 "min_p": gene_p[g], "n_celltype_assoc": int(gene_n[g]),
                 "degree": G.degree(e),
                 "is_drugged": e in drugged, "n_drugbank_drugs": drugged.get(e, 0),
                 "dist_to_druggable_proteome": float(d),
                 "tractability_z": float(z)})
tr = pd.DataFrame(rows).sort_values("tractability_z")
tr = tr.merge(drg[["gene", "tier"]], on="gene", how="left")
tr.to_csv("results/gene_tractability_score.csv", index=False)

a = tr.loc[tr["is_drugged"], "tractability_z"]; b = tr.loc[~tr["is_drugged"], "tractability_z"]
u = mannwhitneyu(a, b, alternative="less")
print(f"\nsanity check - already-drugged risk genes sit closer to the druggable proteome: "
      f"median z {a.median():+.2f} (n={len(a)}) vs {b.median():+.2f} (n={len(b)}), "
      f"P={u.pvalue:.3e}")
orph = tr[~tr["is_drugged"]]
print(f"\nMost tractable currently-undrugged risk genes "
      f"(closest to the liganded proteome, of {len(orph)}):")
print(orph.nsmallest(20, "tractability_z")[
    ["gene", "direction", "n_celltype_assoc", "min_p", "dist_to_druggable_proteome",
     "tractability_z"]].to_string(index=False))
json.dump({"drugged_vs_not_p": float(u.pvalue),
           "median_z_drugged": float(a.median()),
           "median_z_undrugged": float(b.median())},
          open("results/tractability_validation.json", "w"), indent=2)
print("\nDone.")
