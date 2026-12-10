#!/usr/bin/env python3
"""
05 - Druggability annotation of the risk genes and network-proximity drug repurposing.

Part 1  Ligandability / tractability tiers per risk gene, with the direction of
        pharmacological action required by the TWAS (inhibit a risk-increasing gene,
        activate a protective one).
Part 2  Network proximity (Guney et al., Nat Commun 2016): for every compound with at
        least one target in the network, the average shortest-path distance from its
        target set to the cell-type risk module, z-scored against 1,000 degree-matched
        random target sets. Significantly proximal compounds act on the neighbourhood
        the genetics implicates.
"""
import pandas as pd, numpy as np, json, pickle, os
import networkx as nx
from collections import defaultdict

np.random.seed(4)
NPERM = 1000

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
ent2sym = {v: k for k, v in sym2ent.items()}
risk["entrez"] = risk["gene"].map(sym2ent)
G = pickle.load(open("resources/ppi_graph.pkl", "rb"))

targ = pd.read_csv("resources/drugbank_targets.tsv", sep="\t")
drugs = pd.read_csv("resources/drugbank_drugs.tsv", sep="\t").set_index("drugbank_id")
bind = pd.read_csv("resources/bindingdb.tsv", sep="\t")
cbg = pd.read_csv("resources/hetionet_CbG.tsv", sep="\t").dropna()
cbg["entrez"] = cbg["entrez"].astype(int)

INHIB = {"inhibitor", "antagonist", "blocker", "inverse agonist", "negative modulator",
         "suppressor", "inactivator", "inhibitory allosteric modulator", "antisense oligonucleotide",
         "degradation", "cleavage", "inhibition of synthesis", "weak inhibitor",
         "partial antagonist", "downregulator", "translocation inhibitor", "neutralizer",
         "inhibitory immune response"}
ACTIV = {"agonist", "activator", "inducer", "positive modulator", "potentiator",
         "stimulator", "partial agonist", "positive allosteric modulator", "cofactor",
         "binder", "chaperone", "stabilization", "upregulator"}


def action_class(a):
    if not isinstance(a, str) or not a:
        return "unknown"
    parts = {x.strip().lower() for x in a.split("|")}
    if parts & INHIB:
        return "inhibitory"
    if parts & ACTIV:
        return "activating"
    return "other"


targ["action_class"] = targ["actions"].map(action_class)
targ["approved"] = targ["drugbank_id"].map(
    lambda d: "approved" in str(drugs["groups"].get(d, "")))

# ------------------------------------------------------------------ Part 1
gene_dir = (risk.groupby("gene")
            .agg(mean_z=("z_best", "mean"),
                 min_p=("p_best", "min"),
                 n_ct=("cell_type", "size"),
                 tissues=("tissue", lambda s: "|".join(sorted(set(s)))),
                 cell_types=("cell_type", lambda s: "|".join(sorted(set(s)))))
            .reset_index())
gene_dir["direction"] = np.where(gene_dir["mean_z"] > 0, "risk-increasing", "protective")
gene_dir["required_action"] = np.where(gene_dir["mean_z"] > 0, "inhibitory", "activating")
gene_dir["entrez"] = gene_dir["gene"].map(sym2ent)

by_gene = defaultdict(lambda: {"matched_approved": [], "any_approved": [], "any_drug": [],
                               "bindingdb": [], "hetionet": []})
for r in targ.itertuples(index=False):
    s = r.gene_symbol
    if not isinstance(s, str):
        continue
    nm = drugs["name"].get(r.drugbank_id, r.drugbank_id)
    by_gene[s]["any_drug"].append(nm)
    if r.approved:
        by_gene[s]["any_approved"].append(f"{nm}[{r.action_class}]")
for r in bind.itertuples(index=False):
    if isinstance(r.gene_symbol, str) and r.affinity_nM <= 10000:
        by_gene[r.gene_symbol]["bindingdb"].append(f"{r.drugbank_name}({r.affinity_nM:.0f}nM)")
for r in cbg.itertuples(index=False):
    s = ent2sym.get(int(r.entrez))
    if s:
        by_gene[s]["hetionet"].append(drugs["name"].get(r.drugbank_id, r.drugbank_id))

rows = []
for r in gene_dir.itertuples(index=False):
    g = r.gene; d = by_gene.get(g, None)
    matched = []
    if d:
        sub = targ[(targ["gene_symbol"] == g) & (targ["approved"]) &
                   (targ["action_class"] == r.required_action)]
        matched = sorted({drugs["name"].get(x, x) for x in sub["drugbank_id"]})
    n_app = len(set(d["any_approved"])) if d else 0
    n_any = len(set(d["any_drug"])) if d else 0
    n_bdb = len(set(d["bindingdb"])) if d else 0
    n_het = len(set(d["hetionet"])) if d else 0
    if matched:
        tier = "T1: approved drug, direction-matched"
    elif n_app:
        tier = "T2: approved drug binds target"
    elif n_any or n_bdb or n_het:
        tier = "T3: experimental ligand available"
    else:
        tier = "T4: no known ligand"
    rows.append({**r._asdict(), "tier": tier,
                 "n_matched_approved": len(matched),
                 "matched_approved_drugs": "|".join(matched[:12]),
                 "n_approved_binders": n_app,
                 "approved_binders": "|".join(sorted(set(d["any_approved"]))[:12]) if d else "",
                 "n_any_drugbank": n_any,
                 "n_bindingdb_ligands": n_bdb,
                 "bindingdb_examples": "|".join(sorted(set(d["bindingdb"]))[:8]) if d else "",
                 "n_hetionet_compounds": n_het})
drg = pd.DataFrame(rows).drop(columns=["Index"], errors="ignore")
drg = drg.sort_values(["tier", "min_p"])
drg.to_csv("results/gene_druggability.csv", index=False)

print("Druggability tiers across the", len(drg), "risk genes:")
print(drg["tier"].value_counts().to_string())
print("\nBy TWAS direction:")
print(pd.crosstab(drg["tier"], drg["direction"]).to_string())
print("\nTier-1 genes (approved drug with the pharmacology the genetics calls for):")
print(drg[drg["tier"].str.startswith("T1")][
    ["gene", "direction", "n_ct", "min_p", "matched_approved_drugs"]].to_string(index=False))

# ------------------------------------------------------------------ Part 2
nodes = sorted(G.nodes()); nidx = {n: i for i, n in enumerate(nodes)}; NN = len(nodes)
module_genes = sorted({int(e) for e in risk["entrez"].dropna() if int(e) in G})
print(f"\nBFS from {len(module_genes)} module genes over {NN} network nodes ...")
DIST = np.full((len(module_genes), NN), np.inf, dtype=np.float32)
for r_, e in enumerate(module_genes):
    for n, d in nx.single_source_shortest_path_length(G, e).items():
        DIST[r_, nidx[n]] = d
mg_row = {e: i for i, e in enumerate(module_genes)}
print("distances computed")

deg = dict(G.degree())
sorted_nodes = sorted(deg, key=lambda n: deg[n])
NBIN = 100
bins = defaultdict(list)
node_bin = {}
for i, n in enumerate(sorted_nodes):
    b = i * NBIN // len(sorted_nodes)
    bins[b].append(nidx[n]); node_bin[n] = b
bins = {b: np.array(v) for b, v in bins.items()}

drug_targets = (targ[targ["gene_symbol"].notna()]
                .assign(ent=lambda d: d["gene_symbol"].map(sym2ent))
                .dropna(subset=["ent"]))
drug_targets["ent"] = drug_targets["ent"].astype(int)
drug_targets = drug_targets[drug_targets["ent"].isin(G)]
dt = drug_targets.groupby("drugbank_id")["ent"].apply(lambda s: sorted(set(s))).to_dict()
dt = {k: v for k, v in dt.items() if 1 <= len(v) <= 50}
print(f"compounds with mapped targets in the network: {len(dt)}")

# degree-matched random target sets, shared by every drug with the same degree profile
rand_cache = {}


def random_sets(targets):
    key = tuple(sorted(node_bin[t] for t in targets))
    if key not in rand_cache:
        rand_cache[key] = np.column_stack(
            [np.random.choice(bins[b], NPERM) for b in key])
    return rand_cache[key]


prox_rows = []
for (tissue, ct), grp in risk.groupby(["tissue", "cell_type"]):
    mod = sorted({int(e) for e in grp["entrez"].dropna() if int(e) in G})
    if len(mod) < 5:
        continue
    # dmin[v] = shortest-path distance from node v to the nearest module gene
    dmin = DIST[[mg_row[m] for m in mod]].min(axis=0)
    finite = np.isfinite(dmin)
    for dbid, tg in dt.items():
        ti_ = np.array([nidx[t] for t in tg])
        if not finite[ti_].any():
            continue
        d_obs = float(dmin[ti_][finite[ti_]].mean())
        rs = random_sets(tg)
        nd = dmin[rs]
        ok = np.isfinite(nd).all(axis=1)
        null = nd[ok].mean(axis=1)
        if len(null) < 100 or null.std(ddof=1) == 0:
            continue
        z = (d_obs - null.mean()) / null.std(ddof=1)
        p = (np.sum(null <= d_obs) + 1) / (len(null) + 1)
        prox_rows.append({"tissue": tissue, "cell_type": ct, "drugbank_id": dbid,
                          "drug_name": drugs["name"].get(dbid, dbid),
                          "groups": drugs["groups"].get(dbid, ""),
                          "n_targets": len(tg), "d_closest": d_obs,
                          "z_proximity": z, "p_proximity": p,
                          "targets": "|".join(ent2sym.get(t, str(t)) for t in tg)})
    print(f"  proximity done: {tissue}/{ct} (module {len(mod)} genes)")

prox = pd.DataFrame(prox_rows)


def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = np.empty_like(p)
    q[o] = np.minimum(1, np.minimum.accumulate(
        (p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1])
    return q


# The permutation p-value is floored at 1/(NPERM+1), which is too coarse for multiple
# testing across ~4,700 compounds. Following Guney et al., significance is taken from the
# proximity z-score under a normal approximation, with the empirical permutation p kept
# as a reported sanity check.
from scipy.stats import norm as _norm
prox["p_z"] = _norm.cdf(prox["z_proximity"])
prox["fdr_proximity"] = prox.groupby(["tissue", "cell_type"])["p_z"].transform(bh)
prox = prox.sort_values(["tissue", "cell_type", "z_proximity"])
prox.to_csv("results/network_proximity.csv.gz", index=False, compression="gzip")
sig = prox[(prox["z_proximity"] < -1.645) & (prox["fdr_proximity"] < 0.05)]
sig.to_csv("results/network_proximity_significant.csv", index=False)
print(f"\nsignificantly proximal compound x cell-type pairs: {len(sig)} "
      f"of {len(prox)} tested")
print(sig.groupby(["tissue", "cell_type"]).size().to_string())
print("\nMost recurrent proximal compounds:")
print(sig.groupby(["drug_name", "groups"]).agg(
    n_celltypes=("cell_type", "size"), mean_z=("z_proximity", "mean"),
    targets=("targets", "first")).sort_values("n_celltypes", ascending=False)
    .head(25).to_string())
print("\nDone.")
