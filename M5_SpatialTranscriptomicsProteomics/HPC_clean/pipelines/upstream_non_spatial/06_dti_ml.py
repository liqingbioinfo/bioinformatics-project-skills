#!/usr/bin/env python3
"""
06 - Machine-learning drug-target interaction (DTI) prediction for the CRC risk genes.

Model: Neighbourhood-Regularised Logistic Matrix Factorisation (NRLMF; Liu et al.,
PLoS Comput Biol 2016), implemented from scratch with AdaGrad.

  * interaction matrix Y   : DrugBank human targets + BindingDB bindings <= 1 uM
  * drug similarity  Sd    : DrugBank 2D chemical structure similarity
  * target similarity St   : network-diffusion cosine similarity on the PPI graph,
                             averaged with pathway co-membership (Jaccard)
  * neighbourhood regularisation ties latent vectors of similar drugs / similar targets,
    which is what allows scores to be inferred for risk genes that have no known ligand.

Performance is measured by 5-fold cross-validation over known interactions
(AUROC / AUPR against unobserved pairs), and against a degree-only baseline.
"""
import pandas as pd, numpy as np, json, pickle, gzip
import scipy.sparse as sp
from sklearn.metrics import roc_auc_score, average_precision_score

np.random.seed(5)
R_DIM, C_POS, LAM, ALPHA_N, K_NN, N_ITER, LR = 50, 5.0, 0.625, 0.1, 5, 120, 0.1

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
ent2sym = {v: k for k, v in sym2ent.items()}
G = pickle.load(open("resources/ppi_graph.pkl", "rb"))
targ = pd.read_csv("resources/drugbank_targets.tsv", sep="\t")
bind = pd.read_csv("resources/bindingdb.tsv", sep="\t")
drugs = pd.read_csv("resources/drugbank_drugs.tsv", sep="\t").set_index("drugbank_id")
pw = pd.read_pickle("resources/pathways.pkl")

risk_genes = sorted({g for g in risk["gene"].unique() if g in sym2ent})

# ---------------------------------------------------------------- interactions
pairs = set()
for r in targ.itertuples(index=False):
    if isinstance(r.gene_symbol, str):
        pairs.add((r.drugbank_id, r.gene_symbol))
for r in bind.itertuples(index=False):
    if isinstance(r.gene_symbol, str) and r.affinity_nM <= 1000:
        pairs.add((r.drugbank_id, r.gene_symbol))
print(f"known drug-target pairs: {len(pairs)}")

drug_ids = sorted({d for d, _ in pairs})
tgt_syms = sorted({t for _, t in pairs} | set(risk_genes))
di = {d: i for i, d in enumerate(drug_ids)}
ti = {t: i for i, t in enumerate(tgt_syms)}
Y = np.zeros((len(drug_ids), len(tgt_syms)), dtype=np.float32)
for d, t in pairs:
    Y[di[d], ti[t]] = 1
print(f"interaction matrix: {Y.shape}, density {Y.mean():.5f}")
print(f"risk genes in matrix: {len(risk_genes)}, of which with >=1 known drug: "
      f"{int(sum(Y[:, ti[g]].sum() > 0 for g in risk_genes))}")

# ---------------------------------------------------------------- drug similarity
Sd = np.eye(len(drug_ids), dtype=np.float32)
with gzip.open("/tmp/drugbank/data/similarity-slim.tsv.gz", "rt") as f:
    next(f)
    for line in f:
        a, b, s = line.rstrip("\n").split("\t")
        ia, ib = di.get(a), di.get(b)
        if ia is not None and ib is not None:
            v = float(s); Sd[ia, ib] = v; Sd[ib, ia] = v
print(f"drug chemical similarity filled: {(Sd > 0).sum()} entries")

# ---------------------------------------------------------------- target similarity
nodes = sorted(G.nodes()); idx = {n: i for i, n in enumerate(nodes)}; N = len(nodes)
rows, cols, vals = [], [], []
for a, b, d in G.edges(data=True):
    rows += [idx[a], idx[b]]; cols += [idx[b], idx[a]]; vals += [d["weight"]] * 2
A = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
deg = np.asarray(A.sum(axis=0)).ravel(); deg[deg == 0] = 1
W = sp.csr_matrix(A.multiply(sp.csr_matrix(1.0 / deg)))

net_t = [t for t in tgt_syms if sym2ent.get(t) in idx]
S0 = np.zeros((N, len(net_t)), dtype=np.float32)
for j, t in enumerate(net_t):
    S0[idx[sym2ent[t]], j] = 1.0
P = S0.copy()
for _ in range(30):
    P = 0.7 * (W @ P) + 0.3 * S0
Pn = P / (np.linalg.norm(P, axis=0, keepdims=True) + 1e-12)
Snet = Pn.T @ Pn
print(f"network diffusion similarity for {len(net_t)} targets")

pw_sets = {}
for r in pw.itertuples(index=False):
    for e in r.gene_list:
        try:
            s = ent2sym.get(int(e))
        except Exception:
            continue
        if s in ti:
            pw_sets.setdefault(s, set()).add(r.identifier)

St = np.zeros((len(tgt_syms), len(tgt_syms)), dtype=np.float32)
ni = {t: j for j, t in enumerate(net_t)}
rows_net = np.array([ti[t] for t in net_t])
St[np.ix_(rows_net, rows_net)] = 0.7 * Snet
# pathway co-membership as a sparse incidence product
pw_ids = sorted({p for s in pw_sets.values() for p in s})
pidx = {p: i for i, p in enumerate(pw_ids)}
Minc = sp.lil_matrix((len(tgt_syms), len(pw_ids)), dtype=np.float32)
for g, ps in pw_sets.items():
    for p in ps:
        Minc[ti[g], pidx[p]] = 1
Minc = sp.csr_matrix(Minc)
inter = np.asarray((Minc @ Minc.T).todense(), dtype=np.float32)
sizes = np.asarray(Minc.sum(axis=1)).ravel()
union = sizes[:, None] + sizes[None, :] - inter
with np.errstate(divide="ignore", invalid="ignore"):
    jac = np.where(union > 0, inter / union, 0.0).astype(np.float32)
St += 0.3 * jac
np.fill_diagonal(St, 1.0)
del inter, union, jac
print("target similarity built")


def knn_sparse_laplacian(S, k=K_NN):
    S = S.copy(); np.fill_diagonal(S, 0)
    n = S.shape[0]
    kk = min(k, n - 1)
    nb = np.argpartition(-S, kk, axis=1)[:, :kk]
    r = np.repeat(np.arange(n), kk)
    c = nb.ravel()
    v = S[r, c]
    keep = v > 0
    A_ = sp.csr_matrix((v[keep], (r[keep], c[keep])), shape=(n, n))
    A_ = A_.maximum(A_.T)
    d = np.asarray(A_.sum(axis=1)).ravel()
    return sp.csr_matrix(sp.diags(d) - A_)


Ld = knn_sparse_laplacian(Sd)
Lt = knn_sparse_laplacian(St)
del Sd, St
print(f"Laplacians: Ld nnz={Ld.nnz}, Lt nnz={Lt.nnz}")


def nrlmf(Ytr, n_iter=N_ITER):
    nd, nt = Ytr.shape
    rng = np.random.default_rng(0)
    U = rng.normal(0, 1 / np.sqrt(R_DIM), (nd, R_DIM)).astype(np.float32)
    V = rng.normal(0, 1 / np.sqrt(R_DIM), (nt, R_DIM)).astype(np.float32)
    gU = np.zeros_like(U); gV = np.zeros_like(V)
    Yc = 1 + C_POS * Ytr - Ytr
    for it in range(n_iter):
        Z = U @ V.T
        Pr = 1.0 / (1.0 + np.exp(-np.clip(Z, -30, 30)))
        Egrad = C_POS * Ytr - Yc * Pr
        dU = Egrad @ V - LAM * U - ALPHA_N * (Ld @ U)
        dV = Egrad.T @ U - LAM * V - ALPHA_N * (Lt @ V)
        gU += dU ** 2; gV += dV ** 2
        U += LR * dU / (np.sqrt(gU) + 1e-8)
        V += LR * dV / (np.sqrt(gV) + 1e-8)
    return U, V


def predict(U, V):
    return 1.0 / (1.0 + np.exp(-np.clip(U @ V.T, -30, 30)))


# ---------------------------------------------------------------- cross-validation
# Negatives are sampled to MATCH the drug- and target-degree of each held-out positive.
# With uniformly sampled negatives a trivial "popularity" score (drug degree x target
# degree) reaches AUROC ~0.90, so an unmatched benchmark measures almost nothing. Under
# degree-matched sampling the popularity baseline is uninformative by construction and
# the AUROC reflects whether chemistry and network context actually add information.
tdeg = Y.sum(0); ddeg = Y.sum(1)


def decile(v):
    r = np.argsort(np.argsort(v))
    return (r * 10 // len(v)).astype(int)


ddec, tdec = decile(ddeg), decile(tdeg)
neg_pool = {}
zero_d, zero_t = np.where(Y == 0)
for a in range(10):
    for b in range(10):
        m = (ddec[zero_d] == a) & (tdec[zero_t] == b)
        if m.sum():
            neg_pool[(a, b)] = np.column_stack([zero_d[m], zero_t[m]])

pos = np.argwhere(Y == 1)
order = np.random.permutation(len(pos))
folds = np.array_split(order, 5)
aurocs, auprs, base_auroc, base_unmatched = [], [], [], []
for k, fo in enumerate(folds):
    Ytr = Y.copy()
    held = pos[fo]
    Ytr[held[:, 0], held[:, 1]] = 0
    U, V = nrlmf(Ytr)
    S = predict(U, V)
    negs = []
    for d, t in held:
        key = (ddec[d], tdec[t])
        pool = neg_pool.get(key)
        if pool is None or len(pool) == 0:
            continue
        negs.append(pool[np.random.randint(len(pool), size=5)])
    neg = np.vstack(negs)
    ytrue = np.r_[np.ones(len(held)), np.zeros(len(neg))]
    ysc = np.r_[S[held[:, 0], held[:, 1]], S[neg[:, 0], neg[:, 1]]]
    aurocs.append(roc_auc_score(ytrue, ysc)); auprs.append(average_precision_score(ytrue, ysc))
    bsc = np.r_[ddeg[held[:, 0]] * tdeg[held[:, 1]], ddeg[neg[:, 0]] * tdeg[neg[:, 1]]]
    base_auroc.append(roc_auc_score(ytrue, bsc))
    un = np.argwhere(Y == 0)
    un = un[np.random.choice(len(un), len(held) * 5, replace=False)]
    yu = np.r_[np.ones(len(held)), np.zeros(len(un))]
    su = np.r_[ddeg[held[:, 0]] * tdeg[held[:, 1]], ddeg[un[:, 0]] * tdeg[un[:, 1]]]
    base_unmatched.append(roc_auc_score(yu, su))
    print(f"  fold {k+1}: AUROC={aurocs[-1]:.3f} AUPR={auprs[-1]:.3f} | degree baseline "
          f"{base_auroc[-1]:.3f} (degree-matched) / {base_unmatched[-1]:.3f} (unmatched)")

cv = {"auroc_mean": float(np.mean(aurocs)), "auroc_sd": float(np.std(aurocs, ddof=1)),
      "aupr_mean": float(np.mean(auprs)), "aupr_sd": float(np.std(auprs, ddof=1)),
      "degree_baseline_auroc_matched": float(np.mean(base_auroc)),
      "degree_baseline_auroc_unmatched": float(np.mean(base_unmatched)),
      "negative_sampling": "degree-matched, 5 negatives per held-out positive",
      "n_positives": int(len(pos)), "n_drugs": int(Y.shape[0]), "n_targets": int(Y.shape[1])}
print(f"\n5-fold CV (degree-matched negatives): AUROC={cv['auroc_mean']:.3f}"
      f"+-{cv['auroc_sd']:.3f}, AUPR={cv['aupr_mean']:.3f}+-{cv['aupr_sd']:.3f}; "
      f"popularity baseline {cv['degree_baseline_auroc_matched']:.3f}")
json.dump(cv, open("results/dti_cv_performance.json", "w"), indent=2)

# ---------------------------------------------------------------- final model
U, V = nrlmf(Y)
S = predict(U, V)

# Raw factorisation scores are dominated by promiscuous entities (cofactors, nutrients,
# endogenous metabolites) that bind hundreds of proteins. Ranking is therefore done on a
# drug-specificity-adjusted score: how far above that compound's own mean this target
# sits, in units of its own SD. Non-drug-like entities are also excluded outright.
Sz = (S - S.mean(axis=1, keepdims=True)) / (S.std(axis=1, keepdims=True) + 1e-9)

EXCLUDE = {"glutathione", "adenosine triphosphate", "glycine", "adenosine monophosphate",
           "nadh", "nicotinamide adenine dinucleotide", "water", "oxygen", "zinc",
           "copper", "calcium", "magnesium", "iron", "manganese", "l-glutamic acid",
           "s-adenosylmethionine", "pyridoxal phosphate", "flavin adenine dinucleotide",
           "coenzyme a", "heme", "guanosine-5'-triphosphate", "phosphate ion",
           "cholesterol", "l-cysteine", "l-alanine", "l-serine", "l-aspartic acid"}
drug_ok = []
for d in drug_ids:
    nm = str(drugs["name"].get(d, d)).strip().lower()
    grp = str(drugs["groups"].get(d, ""))
    n_t = Y[di[d]].sum()
    ok = (nm not in EXCLUDE) and ("nutraceutical" not in grp) and (n_t <= 50)
    drug_ok.append(ok)
drug_ok = np.array(drug_ok)
print(f"compounds retained after drug-likeness filtering: {drug_ok.sum()} of {len(drug_ids)}")

gene_dir = risk.groupby("gene")["z_best"].mean()
approved = {d for d in drug_ids if "approved" in str(drugs["groups"].get(d, ""))}
rows = []
for g in risk_genes:
    j = ti[g]
    known = set(np.where(Y[:, j] == 1)[0])
    sc = Sz[:, j].copy()
    sc[~drug_ok] = -np.inf
    ordr = np.argsort(-sc)
    rank = 0
    for i in ordr:
        if i in known or not np.isfinite(sc[i]):
            continue
        rank += 1
        if rank > 15:
            break
        d = drug_ids[i]
        rows.append({"gene": g, "entrez": sym2ent[g],
                     "twas_direction": "risk-increasing" if gene_dir[g] > 0 else "protective",
                     "n_known_drugs": len(known),
                     "rank": rank, "drugbank_id": d,
                     "drug_name": drugs["name"].get(d, d),
                     "groups": drugs["groups"].get(d, ""),
                     "approved": d in approved,
                     "dti_score": float(S[i, j]),
                     "dti_specificity_z": float(Sz[i, j])})
pred = pd.DataFrame(rows)
pred.to_csv("results/dti_predictions.csv", index=False)
print(f"\npredicted DTIs written: {len(pred)} rows for {pred['gene'].nunique()} risk genes")

orphan = [g for g in risk_genes if Y[:, ti[g]].sum() == 0]
print(f"risk genes with no known ligand: {len(orphan)}")
print("\nTop predictions for previously undrugged risk genes (approved compounds only):")
op = pred[(pred["gene"].isin(orphan)) & (pred["approved"])].sort_values("dti_specificity_z", ascending=False)
print(op.head(25)[["gene", "twas_direction", "drug_name", "dti_score", "dti_specificity_z"]].to_string(index=False))
op.to_csv("results/dti_predictions_orphan_genes.csv", index=False)
np.savez_compressed("results/dti_score_matrix.npz", S=S.astype(np.float32),
                    drug_ids=np.array(drug_ids), targets=np.array(tgt_syms))
print("\nDone.")
