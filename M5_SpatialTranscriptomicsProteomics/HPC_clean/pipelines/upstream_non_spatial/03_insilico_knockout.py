#!/usr/bin/env python3
"""
03 - In silico (virtual) knockout of cell-type-specific CRC risk genes.

Three complementary engines
  A. Network-propagation virtual KO  : random-walk-with-restart influence profile of
                                       each gene on a 19k-node multi-layer molecular
                                       network -> predicted KO transcriptional signature.
  B. Module-dismantling virtual KO   : delete the gene from the network, recompute the
                                       cell-type risk-module diffusion profile, and
                                       measure the total-variation shift (how much the
                                       module's information flow depends on that gene).
  C. Experimental virtual KO (LINCS) : consensus shRNA knockdown signature of the gene
                                       from LINCS L1000 (where available), i.e. what the
                                       transcriptome actually does when the gene is lost.

Validation built in
  * A vs C  : does the in silico signature predict the real knockdown signature?
  * KO impact vs core-essential / non-essential reference gene sets (AUROC).
  * KO signature vs CRC disease signature: does losing a risk-increasing gene move the
    transcriptome away from the colorectal-cancer state?
"""
import pandas as pd, numpy as np, json, pickle, bz2, os
import networkx as nx
import scipy.sparse as sp
from scipy.stats import spearmanr, mannwhitneyu, rankdata

np.random.seed(0)
os.makedirs("results", exist_ok=True)
ALPHA = 0.3          # restart probability
N_ITER = 40

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
ent2sym = {v: k for k, v in sym2ent.items()}
G = pickle.load(open("resources/ppi_graph.pkl", "rb"))
DG = pickle.load(open("resources/reg_graph.pkl", "rb"))

risk["entrez"] = risk["gene"].map(sym2ent)

# ------------------------------------------------------------------ network
nodes = sorted(set(G.nodes()) | set(DG.nodes()))
idx = {n: i for i, n in enumerate(nodes)}
N = len(nodes)
print(f"combined network: {N} nodes")

rows, cols, vals = [], [], []
for a, b, d in G.edges(data=True):
    w = d["weight"]
    rows += [idx[a], idx[b]]; cols += [idx[b], idx[a]]; vals += [w, w]
for a, b, d in DG.edges(data=True):
    rows.append(idx[b]); cols.append(idx[a]); vals.append(0.8)   # a regulates b
A = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
A = A.maximum(A.T.multiply(0))          # keep as is (directed reg + undirected ppi)
print(f"adjacency nnz: {A.nnz}")

deg = np.asarray(A.sum(axis=0)).ravel()
deg[deg == 0] = 1.0
W = A.multiply(sp.csr_matrix(1.0 / deg))      # column-stochastic
W = sp.csr_matrix(W)


def rwr(seed_matrix, W, alpha=ALPHA, n_iter=N_ITER):
    """seed_matrix: (N,k) column-normalised restart distributions."""
    P = seed_matrix.copy()
    for _ in range(n_iter):
        P = (1 - alpha) * (W @ P) + alpha * seed_matrix
    return P


# ------------------------------------------- A. per-gene influence profiles
cand = risk[["gene", "entrez"]].dropna().drop_duplicates()
cand["entrez"] = cand["entrez"].astype(int)
cand = cand[cand["entrez"].isin(idx)]
cand_genes = cand["gene"].tolist()
cand_ent = cand["entrez"].tolist()
print(f"risk genes in network: {len(cand_ent)}")

# background set of 1500 random network genes for null distributions (degree-spread)
bg_pool = [n for n in nodes if n not in set(cand_ent)]
bg_ent = list(np.random.choice(bg_pool, size=1500, replace=False))

all_ent = cand_ent + bg_ent
S = sp.lil_matrix((N, len(all_ent)))
for j, e in enumerate(all_ent):
    S[idx[e], j] = 1.0
S = sp.csr_matrix(S)
print("running RWR for", len(all_ent), "seeds ...")
PI = rwr(S.toarray().astype(np.float32), W)
print("influence profiles:", PI.shape)

# ------------------------------------------- C. LINCS knockdown signatures
KDF = "/tmp/lincs/data/consensi/consensi-knockdown.tsv.bz2"
with bz2.open(KDF, "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
lincs_genes = [int(x) for x in hdr[1:]]
lincs_pos = {g: i for i, g in enumerate(lincs_genes)}

want = set(cand_ent) | set(bg_ent)
kd_rows, kd_ids = [], []
with bz2.open(KDF, "rt") as f:
    next(f)
    for line in f:
        p, rest = line.split("\t", 1)
        p = int(p)
        if p in want:
            kd_ids.append(p)
            kd_rows.append(np.fromstring(rest, sep="\t", dtype=np.float32))
KD = np.vstack(kd_rows)
kd_index = {g: i for i, g in enumerate(kd_ids)}
print(f"LINCS knockdown signatures retrieved: {KD.shape} "
      f"({sum(1 for g in cand_ent if g in kd_index)} risk genes)")

# ------------------------------------------- A vs C validation
lincs_in_net = [g for g in lincs_genes if g in idx]
li_rowsel = [lincs_pos[g] for g in lincs_in_net]
li_netsel = [idx[g] for g in lincs_in_net]
print(f"LINCS genes present in network: {len(lincs_in_net)}")

# in silico KO signature = negative influence profile restricted to LINCS genes
seed_pos = {e: j for j, e in enumerate(all_ent)}
val_genes = [g for g in cand_ent if g in kd_index]
insilico = np.vstack([-PI[li_netsel, seed_pos[g]] for g in val_genes])
observed = np.vstack([KD[kd_index[g]][li_rowsel] for g in val_genes])

# mask out the knocked-down gene itself
diag_mask = np.ones_like(insilico, dtype=bool)
pos_in_li = {g: i for i, g in enumerate(lincs_in_net)}
for r, g in enumerate(val_genes):
    if g in pos_in_li:
        diag_mask[r, pos_in_li[g]] = False

match_rho, null_rho = [], []
for r in range(len(val_genes)):
    m = diag_mask[r]
    rho = spearmanr(insilico[r][m], observed[r][m]).statistic
    match_rho.append(rho)
    # null: same in silico profile vs 20 mismatched observed signatures
    for rr in np.random.choice([x for x in range(len(val_genes)) if x != r],
                               size=min(20, len(val_genes) - 1), replace=False):
        null_rho.append(spearmanr(insilico[r][m], observed[rr][m]).statistic)

match_rho = np.array(match_rho); null_rho = np.array(null_rho)
u = mannwhitneyu(match_rho, null_rho, alternative="greater")
auroc = u.statistic / (len(match_rho) * len(null_rho))
print(f"\n[Validation A vs C] matched rho median={np.median(match_rho):.4f}  "
      f"null median={np.median(null_rho):.4f}  AUROC={auroc:.3f}  P={u.pvalue:.3e}")
json.dump({"matched_rho_median": float(np.median(match_rho)),
           "null_rho_median": float(np.median(null_rho)),
           "auroc": float(auroc), "p": float(u.pvalue),
           "n_genes": len(val_genes)},
          open("results/ko_signature_validation.json", "w"), indent=2)
np.save("results/_match_rho.npy", match_rho); np.save("results/_null_rho.npy", null_rho)

# ------------------------------------------- B. module-dismantling KO
def rwr_with_deletion(seed_vec, delete_idx=None):
    if delete_idx is None:
        Wd = W
    else:
        keep = np.ones(N, dtype=np.float32); keep[delete_idx] = 0.0
        Ad = A.multiply(keep[None, :]).multiply(keep[:, None]).tocsr()
        d = np.asarray(Ad.sum(axis=0)).ravel(); d[d == 0] = 1.0
        Wd = sp.csr_matrix(Ad.multiply(sp.csr_matrix(1.0 / d)))
    s = seed_vec.reshape(-1, 1)
    return rwr(s, Wd).ravel()


mod_rows = []
for (tissue, ct), grp in risk.groupby(["tissue", "cell_type"]):
    ents = sorted({int(e) for e in grp["entrez"].dropna() if int(e) in idx})
    if len(ents) < 3:
        continue
    seed = np.zeros(N, dtype=np.float32)
    for e in ents:
        seed[idx[e]] = 1.0
    seed /= seed.sum()
    pi_full = rwr_with_deletion(seed)
    for e in ents:
        s2 = seed.copy(); s2[idx[e]] = 0.0
        if s2.sum() == 0:
            continue
        s2 /= s2.sum()
        pi_ko = rwr_with_deletion(s2, delete_idx=idx[e])
        mask = np.ones(N, dtype=bool); mask[idx[e]] = False
        a = pi_full[mask] / pi_full[mask].sum()
        b = pi_ko[mask] / pi_ko[mask].sum()
        tv = 0.5 * np.abs(a - b).sum()
        mod_rows.append({"tissue": tissue, "cell_type": ct, "entrez": e,
                         "gene": ent2sym.get(e, str(e)),
                         "module_size": len(ents), "tv_distance": tv})
    print(f"  module KO done: {tissue}/{ct} ({len(ents)} genes)")

mod = pd.DataFrame(mod_rows)
mod["tv_z"] = mod.groupby(["tissue", "cell_type"])["tv_distance"].transform(
    lambda s: (s - s.mean()) / (s.std(ddof=1) if s.std(ddof=1) > 0 else 1))
mod.to_csv("results/module_knockout_impact.csv", index=False)
print(f"\nmodule KO rows: {mod.shape[0]}")

# ------------------------------------------- global KO impact per gene
und = G.copy()
art = set(nx.articulation_points(und)) if und.number_of_nodes() else set()

rowsA = []
for j, e in enumerate(all_ent):
    prof = PI[:, j].copy()
    prof[idx[e]] = 0
    p = prof / prof.sum() if prof.sum() > 0 else prof
    p = p[p > 0]
    ent_shannon = -(p * np.log(p)).sum()
    reach = int((prof > 1e-6).sum())
    rowsA.append({"entrez": e, "gene": ent2sym.get(e, str(e)),
                  "is_risk_gene": e in set(cand_ent),
                  "degree_ppi": G.degree(e) if e in G else 0,
                  "out_degree_reg": DG.out_degree(e) if e in DG else 0,
                  "influence_mass": float(prof.sum()),
                  "influence_reach": reach,
                  "influence_entropy": float(ent_shannon),
                  "is_articulation_point": e in art})
imp = pd.DataFrame(rowsA)
# composite network KO impact: reach x concentration, rank-normalised
imp["ko_impact_raw"] = np.log1p(imp["influence_reach"]) * (imp["influence_entropy"])
imp["ko_impact"] = rankdata(imp["ko_impact_raw"]) / len(imp)

# LINCS experimental KO strength
kds = pd.read_csv("/tmp/lincs/data/consensi/signif/dysreg-knockdown-summary.tsv", sep="\t")
kds["n_dysreg"] = kds[["down-imputed", "down-measured", "up-imputed", "up-measured"]].sum(axis=1)
imp = imp.merge(kds[["perturbagen", "n_dysreg"]].rename(columns={"perturbagen": "entrez"}),
                on="entrez", how="left")
imp.to_csv("results/gene_ko_impact.csv", index=False)

sub = imp.dropna(subset=["n_dysreg"])
rho = spearmanr(sub["ko_impact"], sub["n_dysreg"])
print(f"\n[Validation] network KO impact vs LINCS # dysregulated genes: "
      f"rho={rho.statistic:.3f}, P={rho.pvalue:.3e}, n={len(sub)}")

# essentiality benchmark
ref = json.load(open("resources/essentiality_refsets.json"))
ce = set(ref["core_essential"]); ne = set(ref["nonessential"])
imp["ref"] = np.where(imp["gene"].isin(ce), "essential",
                      np.where(imp["gene"].isin(ne), "nonessential", None))
b = imp.dropna(subset=["ref"])
if len(b) > 20:
    x = b[b["ref"] == "essential"]["ko_impact"]; y = b[b["ref"] == "nonessential"]["ko_impact"]
    uu = mannwhitneyu(x, y, alternative="greater")
    print(f"[Validation] KO impact essential(n={len(x)}) vs nonessential(n={len(y)}): "
          f"AUROC={uu.statistic/(len(x)*len(y)):.3f}, P={uu.pvalue:.3e}")
    ess_auroc = uu.statistic / (len(x) * len(y)); ess_p = uu.pvalue
else:
    ess_auroc, ess_p = np.nan, np.nan

# risk genes vs background
xr = imp[imp["is_risk_gene"]]["ko_impact"]; xb = imp[~imp["is_risk_gene"]]["ko_impact"]
ur = mannwhitneyu(xr, xb, alternative="greater")
print(f"[Result] risk genes vs background KO impact: AUROC="
      f"{ur.statistic/(len(xr)*len(xb)):.3f}, P={ur.pvalue:.3e}")

json.dump({"ko_impact_vs_lincs_rho": float(rho.statistic), "ko_impact_vs_lincs_p": float(rho.pvalue),
           "essentiality_auroc": float(ess_auroc), "essentiality_p": float(ess_p),
           "risk_vs_background_auroc": float(ur.statistic/(len(xr)*len(xb))),
           "risk_vs_background_p": float(ur.pvalue)},
          open("results/ko_impact_validation.json", "w"), indent=2)

# ------------------------------------------- KO signatures for downstream use
sig = {}
for g in cand_ent:
    if g in kd_index:
        v = KD[kd_index[g]].astype(np.float32); src = "LINCS"
    else:
        v = np.zeros(len(lincs_genes), dtype=np.float32)
        prof = -PI[:, seed_pos[g]]
        for k, gg in enumerate(lincs_in_net):
            v[lincs_pos[gg]] = prof[k]
        # scale to comparable units
        s = v.std()
        v = v / s * 1.0 if s > 0 else v
        src = "in_silico"
    sig[g] = (v, src)

np.savez_compressed("results/ko_signatures.npz",
                    genes=np.array(list(sig.keys())),
                    source=np.array([sig[g][1] for g in sig]),
                    matrix=np.vstack([sig[g][0] for g in sig]),
                    lincs_genes=np.array(lincs_genes))
print(f"\nKO signatures saved: {len(sig)} genes "
      f"({sum(1 for g in sig if sig[g][1]=='LINCS')} experimental, "
      f"{sum(1 for g in sig if sig[g][1]=='in_silico')} in silico)")

# ------------------------------------------- KO vs CRC disease signature
ds = pd.read_csv("resources/crc_disease_signature.tsv", sep="\t").dropna()
ds["entrez"] = ds["entrez"].astype(int)
ds = ds[ds["entrez"].isin(lincs_pos)]
dpos = [lincs_pos[e] for e in ds["entrez"]]
ddir = ds["dir"].values.astype(float)
print(f"CRC disease signature genes measured in LINCS: {len(dpos)}")

rows = []
for g in cand_ent:
    v, src = sig[g]
    x = v[dpos]
    if np.allclose(x, 0):
        continue
    r = spearmanr(x, ddir)
    rows.append({"entrez": g, "gene": ent2sym.get(g, str(g)), "signature_source": src,
                 "crc_reversal_rho": r.statistic, "crc_reversal_p": r.pvalue})
rev = pd.DataFrame(rows)
rev = rev.merge(risk.groupby("gene")["direction"].agg(
    lambda s: s.mode().iat[0]).rename("twas_direction"), on="gene", how="left")
rev.to_csv("results/ko_crc_signature_reversal.csv", index=False)

ri = rev[rev["twas_direction"] == "risk-increasing"]["crc_reversal_rho"].dropna()
pr = rev[rev["twas_direction"] == "protective"]["crc_reversal_rho"].dropna()
if len(ri) > 5 and len(pr) > 5:
    uu = mannwhitneyu(ri, pr, alternative="less")
    print(f"\n[Result] KO->CRC-signature correlation, risk-increasing (median "
          f"{ri.median():.3f}, n={len(ri)}) vs protective (median {pr.median():.3f}, "
          f"n={len(pr)}): P={uu.pvalue:.3g}")

print("\nDone.")
