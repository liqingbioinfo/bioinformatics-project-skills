#!/usr/bin/env python3
"""
07b - Better-powered pharmacological test: does the genetic risk module predict which
      compounds are selectively potent in colorectal cancer cell lines?

Name-matching GDSC compounds to the LINCS/DrugBank library leaves only ~29 usable
compounds, which cannot support a test. Here the link is made at the TARGET level
instead, which keeps ~200 compounds:

  for every GDSC compound, its annotated protein targets are mapped onto the PPI network
  and its network proximity to each cell-type risk module is computed exactly as in
  script 05 (degree-matched z-score). The question is then whether proximity to the
  genetic risk module predicts selective potency in the 44 colorectal lines.
"""
import pandas as pd, numpy as np, json, pickle, re
import networkx as nx
from collections import defaultdict
from scipy.stats import spearmanr, mannwhitneyu

np.random.seed(7)
NPERM = 1000
CDR = "/tmp/DeepCDR/data"

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
ent2sym = {v: k for k, v in sym2ent.items()}
G = pickle.load(open("resources/ppi_graph.pkl", "rb"))
risk["entrez"] = risk["gene"].map(sym2ent)

ic = pd.read_csv(f"{CDR}/CCLE/GDSC_IC50.csv", index_col=0)
ic.index = [str(i).replace("GDSC:", "") for i in ic.index]
ann = pd.read_csv(f"{CDR}/CCLE/Cell_lines_annotations_20181226.txt", sep="\t")
dl = pd.read_csv(f"{CDR}/GDSC/1.Drug_listMon Jun 24 09_00_55 2019.csv")
dl["drug_id"] = dl["drug_id"].astype(str)

crc = sorted(set(ann.loc[ann["Site_Primary"].astype(str).str.contains(
    "large_intestine", case=False, na=False), "depMapID"].dropna()) & set(ic.columns))
oth = [c for c in ic.columns if c not in crc]

ALIAS = {"MEK1": "MAP2K1", "MEK2": "MAP2K2", "ERK1": "MAPK3", "ERK2": "MAPK1",
         "PI3Kalpha": "PIK3CA", "PI3Kbeta": "PIK3CB", "PI3Kdelta": "PIK3CD",
         "PI3Kgamma": "PIK3CG", "AKT": "AKT1", "mTORC1": "MTOR", "mTORC2": "MTOR",
         "MTORC1": "MTOR", "MTORC2": "MTOR", "TAK1": "MAP3K7", "IKK": "CHUK",
         "AURKA": "AURKA", "GSK3A": "GSK3A", "GSK3B": "GSK3B", "CDK": "CDK1",
         "BCL2L1": "BCL2L1", "HDAC1-10": None, "PLK1": "PLK1", "RAF": "RAF1",
         "BRAF": "BRAF", "FGFR": "FGFR1", "JNK": "MAPK8", "p38": "MAPK14",
         "SRC": "SRC", "ABL": "ABL1", "KIT": "KIT", "RET": "RET", "MET": "MET",
         "TOP1": "TOP1", "TOP2": "TOP2A", "TOP2A": "TOP2A", "HSP90": "HSP90AA1",
         "PARP1": "PARP1", "PARP2": "PARP2", "PKC": "PRKCA", "IGF1R": "IGF1R",
         "ALK": "ALK", "ROCK1": "ROCK1", "ROCK2": "ROCK2", "WEE1": "WEE1",
         "CHK1": "CHEK1", "CHK2": "CHEK2", "ATM": "ATM", "ATR": "ATR",
         "BTK": "BTK", "SYK": "SYK", "JAK1": "JAK1", "JAK2": "JAK2",
         "EGFR": "EGFR", "ERBB2": "ERBB2", "VEGFR": "KDR", "VEGFR2": "KDR",
         "PDGFR": "PDGFRA", "PDGFRA": "PDGFRA", "PDGFRB": "PDGFRB",
         "MDM2": "MDM2", "SMO": "SMO", "PORCN": "PORCN", "TNKS": "TNKS",
         "TNKS2": "TNKS2", "BCL2": "BCL2", "MCL1": "MCL1", "XIAP": "XIAP",
         "EZH2": "EZH2", "DOT1L": "DOT1L", "BRD2": "BRD2", "BRD3": "BRD3",
         "BRD4": "BRD4", "DNMT1": "DNMT1", "NAMPT": "NAMPT", "IDH1": "IDH1"}


def map_targets(s):
    out = set()
    if not isinstance(s, str):
        return out
    for t in re.split(r"[,;/]", s):
        t = t.strip()
        if not t or t.lower().startswith(("antimetabolite", "not ", "others", "other")):
            continue
        cand = ALIAS.get(t, t)
        if cand and cand in sym2ent and sym2ent[cand] in G:
            out.add(sym2ent[cand])
        elif t in sym2ent and sym2ent[t] in G:
            out.add(sym2ent[t])
        elif t.upper() in sym2ent and sym2ent[t.upper()] in G:
            out.add(sym2ent[t.upper()])
    return out


dl["net_targets"] = dl["Targets"].map(map_targets)
dl["n_net_targets"] = dl["net_targets"].map(len)
use = dl[(dl["n_net_targets"] >= 1) & (dl["drug_id"].isin(ic.index))].copy()
use["mean_crc"] = [ic.loc[d, crc].astype(float).mean() for d in use["drug_id"]]
use["mean_other"] = [ic.loc[d, oth].astype(float).mean() for d in use["drug_id"]]
use["n_crc"] = [int(ic.loc[d, crc].notna().sum()) for d in use["drug_id"]]
use = use[use["n_crc"] >= 20].copy()
use["crc_selectivity"] = use["mean_crc"] - use["mean_other"]
# some compounds were screened twice in GDSC under different drug_ids; average them so
# the statistics are not inflated by pseudo-replication
use["crc_selectivity"] = use.groupby("Name")["crc_selectivity"].transform("mean")
use = use.drop_duplicates(subset=["Name"], keep="first").copy()
print(f"GDSC compounds with >=1 target mapped to the network and >=20 CRC lines: {len(use)}")

# ---------------------------------------------------------------- proximity
nodes = sorted(G.nodes()); nidx = {n: i for i, n in enumerate(nodes)}
module_genes = sorted({int(e) for e in risk["entrez"].dropna() if int(e) in G})
DIST = np.full((len(module_genes), len(nodes)), np.inf, dtype=np.float32)
for r_, e in enumerate(module_genes):
    for n, d in nx.single_source_shortest_path_length(G, e).items():
        DIST[r_, nidx[n]] = d
mg_row = {e: i for i, e in enumerate(module_genes)}

deg = dict(G.degree()); sorted_nodes = sorted(deg, key=lambda n: deg[n])
NBIN = 100
bins = defaultdict(list); node_bin = {}
for i, n in enumerate(sorted_nodes):
    b = i * NBIN // len(sorted_nodes)
    bins[b].append(nidx[n]); node_bin[n] = b
bins = {b: np.array(v) for b, v in bins.items()}
cache = {}


def rand_sets(tg):
    key = tuple(sorted(node_bin[t] for t in tg))
    if key not in cache:
        cache[key] = np.column_stack([np.random.choice(bins[b], NPERM) for b in key])
    return cache[key]


rows = []
for (tissue, ct), grp in risk.groupby(["tissue", "cell_type"]):
    mod = sorted({int(e) for e in grp["entrez"].dropna() if int(e) in G})
    if len(mod) < 5:
        continue
    dmin = DIST[[mg_row[m] for m in mod]].min(axis=0)
    for r in use.itertuples(index=False):
        ti_ = np.array([nidx[t] for t in r.net_targets])
        if not np.isfinite(dmin[ti_]).any():
            continue
        d_obs = float(dmin[ti_][np.isfinite(dmin[ti_])].mean())
        nd = dmin[rand_sets(sorted(r.net_targets))]
        ok = np.isfinite(nd).all(axis=1)
        null = nd[ok].mean(axis=1)
        if len(null) < 100 or null.std(ddof=1) == 0:
            continue
        rows.append({"tissue": tissue, "cell_type": ct, "drug_id": r.drug_id,
                     "gdsc_name": r.Name, "targets": "|".join(ent2sym.get(t, str(t)) for t in sorted(r.net_targets)),
                     "z_proximity": (d_obs - null.mean()) / null.std(ddof=1),
                     "crc_selectivity": r.crc_selectivity, "mean_crc": r.mean_crc,
                     "target_pathway": getattr(r, "_5", "")})
P = pd.DataFrame(rows)
P.to_csv("results/gdsc_proximity.csv", index=False)
print(f"proximity computed for {P['drug_id'].nunique()} compounds x "
      f"{P['cell_type'].nunique()} cell types")

best = (P.groupby(["drug_id", "gdsc_name", "targets"])
        .agg(min_z=("z_proximity", "min"), mean_z=("z_proximity", "mean"),
             n_prox=("z_proximity", lambda s: int((s < -1.645).sum())),
             crc_selectivity=("crc_selectivity", "first"),
             mean_crc=("mean_crc", "first")).reset_index())
best.to_csv("results/gdsc_proximity_bydrug.csv", index=False)

out = {}
r1 = spearmanr(best["min_z"], best["crc_selectivity"])
print(f"\n[E] proximity (best z across cell types) vs CRC selectivity, "
      f"n={len(best)} compounds: rho={r1.statistic:+.3f}, P={r1.pvalue:.4f}")
out["proximity_vs_selectivity_spearman"] = {"rho": float(r1.statistic),
                                            "p": float(r1.pvalue), "n": int(len(best))}

a = best.loc[best["n_prox"] > 0, "crc_selectivity"].dropna()
b = best.loc[best["n_prox"] == 0, "crc_selectivity"].dropna()
u = mannwhitneyu(a, b, alternative="less")
auroc = 1 - u.statistic / (len(a) * len(b))
print(f"[E] compounds proximal to >=1 risk module (n={len(a)}) median selectivity "
      f"{a.median():+.3f} vs non-proximal (n={len(b)}) {b.median():+.3f}; "
      f"one-sided P={u.pvalue:.4f}, AUROC={auroc:.3f}")
out["proximal_vs_not"] = {"median_proximal": float(a.median()), "median_other": float(b.median()),
                          "p": float(u.pvalue), "auroc": float(auroc),
                          "n_proximal": int(len(a)), "n_other": int(len(b))}

# direct-target test: compounds that hit a risk gene itself
rg = {sym2ent[g] for g in risk["gene"].unique() if g in sym2ent}
use["hits_risk_gene"] = use["net_targets"].map(lambda s: len(s & rg) > 0)
a2 = use.loc[use["hits_risk_gene"], "crc_selectivity"].dropna()
b2 = use.loc[~use["hits_risk_gene"], "crc_selectivity"].dropna()
if len(a2) >= 3:
    u2 = mannwhitneyu(a2, b2, alternative="less")
    print(f"[F] compounds whose annotated target IS a CRC risk gene (n={len(a2)}): "
          f"median selectivity {a2.median():+.3f} vs {b2.median():+.3f} (n={len(b2)}), "
          f"one-sided P={u2.pvalue:.4f}")
    print("    ", ", ".join(sorted(use.loc[use['hits_risk_gene'], 'Name'].astype(str))))
    out["hits_risk_gene"] = {"median_hit": float(a2.median()), "median_other": float(b2.median()),
                             "p": float(u2.pvalue), "n_hit": int(len(a2)),
                             "drugs": sorted(use.loc[use['hits_risk_gene'], 'Name'].astype(str))}

json.dump(out, open("results/gdsc_proximity_validation.json", "w"), indent=2)
print("\nMost CRC-selective proximal compounds:")
print(best[best["n_prox"] > 0].nsmallest(20, "crc_selectivity")[
    ["gdsc_name", "targets", "min_z", "n_prox", "crc_selectivity"]].to_string(index=False))
print("\nDone.")
