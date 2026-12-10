#!/usr/bin/env python3
"""
03c - Re-run validations V2 and V3 with the correct null.

Random-walk influence is strongly degree-biased, and genes that respond in LINCS
knockdown experiments are themselves biased towards well-connected, highly expressed
genes. A simple Fisher test against "all other genes" therefore reports a huge but
uninterpretable odds ratio. The controlled version below keeps the statistic but
replaces the null with SEED-PERMUTED profiles: the same test applied to another gene's
influence profile. Only the excess over that null is evidence that propagation from the
knocked-out gene specifically predicts its own knockdown consequences.
"""
import pandas as pd, numpy as np, json, pickle, bz2
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

np.random.seed(3)
ALPHA, N_ITER, TOPK = 0.3, 40, 200

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
G = pickle.load(open("resources/ppi_graph.pkl", "rb"))
DG = pickle.load(open("resources/reg_graph.pkl", "rb"))
risk["entrez"] = risk["gene"].map(sym2ent)

nodes = sorted(set(G.nodes()) | set(DG.nodes())); idx = {n: i for i, n in enumerate(nodes)}
N = len(nodes)
rows, cols, vals = [], [], []
for a, b, d in G.edges(data=True):
    rows += [idx[a], idx[b]]; cols += [idx[b], idx[a]]; vals += [d["weight"]] * 2
for a, b, d in DG.edges(data=True):
    rows.append(idx[b]); cols.append(idx[a]); vals.append(0.8)
A = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
deg = np.asarray(A.sum(axis=0)).ravel(); deg[deg == 0] = 1.0
W = sp.csr_matrix(A.multiply(sp.csr_matrix(1.0 / deg)))

L = np.load("results/lincs_experimental_signatures.npz")
KD = L["KD"]; kd_ids = [int(x) for x in L["kd_ids"]]
kdi = {g: i for i, g in enumerate(kd_ids)}
lincs_genes = [int(x) for x in L["lincs_genes"]]
lpos = {g: i for i, g in enumerate(lincs_genes)}

seeds = [g for g in kd_ids if g in idx]
S = np.zeros((N, len(seeds)), dtype=np.float32)
for j, g in enumerate(seeds):
    S[idx[g], j] = 1.0
P = S.copy()
for _ in range(N_ITER):
    P = (1 - ALPHA) * (W @ P) + ALPHA * S
spos = {g: j for j, g in enumerate(seeds)}
print(f"seeds with both network and LINCS KD data: {len(seeds)}")

li_net = [g for g in lincs_genes if g in idx]
li_n = [idx[g] for g in li_net]

dys = pd.read_csv("/tmp/lincs/data/consensi/signif/dysreg-knockdown.tsv", sep="\t")
dys = dys[dys["perturbagen"].isin(seeds)]
dysmap = dys.groupby("perturbagen")["entrez_gene_id"].apply(set).to_dict()

# ---------------------------------------------------------------- V2 controlled
def hit_fraction(profile_gene, sig_gene):
    hits = dysmap.get(sig_gene, set()) & set(li_net)
    if len(hits) < 10:
        return None
    inf = P[li_n, spos[profile_gene]]
    order = np.argsort(-inf)
    top = [li_net[i] for i in order[:TOPK] if li_net[i] not in (profile_gene, sig_gene)]
    return len(set(top) & hits) / len(top)


usable = [g for g in seeds if len(dysmap.get(g, set()) & set(li_net)) >= 10]
print(f"genes with >=10 significantly dysregulated LINCS genes: {len(usable)}")
matched = np.array([hit_fraction(g, g) for g in usable], dtype=float)
mis = []
for g in usable:
    for h in np.random.choice([x for x in usable if x != g], size=10, replace=False):
        mis.append(hit_fraction(g, h))
mis = np.array([m for m in mis if m is not None], dtype=float)
u2 = mannwhitneyu(matched, mis, alternative="greater")
a2 = u2.statistic / (len(matched) * len(mis))
print(f"\n[V2-controlled] fraction of top-{TOPK} influenced genes that are truly "
      f"dysregulated: matched median={np.median(matched):.4f}, seed-permuted "
      f"median={np.median(mis):.4f}, AUROC={a2:.3f}, P={u2.pvalue:.3e}")

# ---------------------------------------------------------------- V3 controlled
def target_enrichment(tf_gene, sig_gene):
    if tf_gene not in DG:
        return None
    tg = {t for t in DG.successors(tf_gene) if t in lpos and t not in (tf_gene, sig_gene)}
    if len(tg) < 5:
        return None
    z = np.abs(KD[kdi[sig_gene]])
    others = [x for x in li_net if x not in tg and x not in (tf_gene, sig_gene)]
    return (np.median([z[lpos[t]] for t in tg]) + 1e-9) / \
           (np.median(z[[lpos[x] for x in others]]) + 1e-9)


tf_seeds = [g for g in seeds if g in DG and len({t for t in DG.successors(g) if t in lpos}) >= 5]
m3 = np.array([target_enrichment(g, g) for g in tf_seeds], dtype=float)
n3 = []
for g in tf_seeds:
    for h in np.random.choice([x for x in tf_seeds if x != g], size=10, replace=False):
        n3.append(target_enrichment(g, h))
n3 = np.array([x for x in n3 if x is not None], dtype=float)
u3 = mannwhitneyu(m3, n3, alternative="greater")
a3 = u3.statistic / (len(m3) * len(n3))
print(f"[V3-controlled] |KD z| enrichment of a gene's own direct regulatory targets: "
      f"matched median fold={np.median(m3):.2f}, seed-permuted median fold="
      f"{np.median(n3):.2f}, AUROC={a3:.3f}, P={u3.pvalue:.3e} (n={len(m3)} regulators)")

json.dump({"v2_controlled": {"auroc": float(a2), "p": float(u2.pvalue),
                             "matched_median": float(np.median(matched)),
                             "null_median": float(np.median(mis)), "n": int(len(matched))},
           "v3_controlled": {"auroc": float(a3), "p": float(u3.pvalue),
                             "matched_median_fold": float(np.median(m3)),
                             "null_median_fold": float(np.median(n3)), "n": int(len(m3))}},
          open("results/ko_validation_controlled.json", "w"), indent=2)
np.save("results/_v2_matched.npy", matched); np.save("results/_v2_null.npy", mis)
np.save("results/_v3_matched.npy", m3); np.save("results/_v3_null.npy", n3)
print("\nDone.")
