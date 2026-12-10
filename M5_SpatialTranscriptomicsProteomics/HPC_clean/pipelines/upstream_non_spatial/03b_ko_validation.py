#!/usr/bin/env python3
"""
03b - Validation of the in silico knockout engine, and directional testing of
      experimental knockdown / overexpression signatures against the CRC state.

Network propagation predicts WHICH genes respond to a knockout (magnitude), not the
sign of the response; the sign comes from the experimental LINCS signatures. The
validations below are written to test exactly those two claims separately.
"""
import pandas as pd, numpy as np, json, pickle, bz2, os
import scipy.sparse as sp
from scipy.stats import spearmanr, mannwhitneyu, fisher_exact

np.random.seed(1)
ALPHA, N_ITER = 0.3, 40

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
ent2sym = {v: k for k, v in sym2ent.items()}
G = pickle.load(open("resources/ppi_graph.pkl", "rb"))
DG = pickle.load(open("resources/reg_graph.pkl", "rb"))
risk["entrez"] = risk["gene"].map(sym2ent)

nodes = sorted(set(G.nodes()) | set(DG.nodes()))
idx = {n: i for i, n in enumerate(nodes)}; N = len(nodes)
rows, cols, vals = [], [], []
for a, b, d in G.edges(data=True):
    rows += [idx[a], idx[b]]; cols += [idx[b], idx[a]]; vals += [d["weight"]] * 2
for a, b, d in DG.edges(data=True):
    rows.append(idx[b]); cols.append(idx[a]); vals.append(0.8)
A = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
deg = np.asarray(A.sum(axis=0)).ravel(); deg[deg == 0] = 1.0
W = sp.csr_matrix(A.multiply(sp.csr_matrix(1.0 / deg)))


def rwr(S):
    P = S.copy()
    for _ in range(N_ITER):
        P = (1 - ALPHA) * (W @ P) + ALPHA * S
    return P


# ---------------------------------------------------------------- LINCS
def load_consensi(kind, want):
    path = f"/tmp/lincs/data/consensi/consensi-{kind}.tsv.bz2"
    with bz2.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        lg = [int(x) for x in hdr[1:]]
        ids, rws = [], []
        for line in f:
            p, rest = line.split("\t", 1)
            p = int(p) if kind != "drugbank" else p
            if p in want:
                ids.append(p); rws.append(np.fromstring(rest, sep="\t", dtype=np.float32))
    return ids, np.vstack(rws), lg


cand = sorted({int(e) for e in risk["entrez"].dropna() if int(e) in idx})
# 800 background genes with LINCS data for the null
with bz2.open("/tmp/lincs/data/consensi/consensi-knockdown.tsv.bz2", "rt") as f:
    next(f); all_kd = [int(l.split("\t", 1)[0]) for l in f]
bg = [g for g in all_kd if g not in set(cand) and g in idx]
bg = list(np.random.choice(bg, size=min(800, len(bg)), replace=False))

kd_ids, KD, lincs_genes = load_consensi("knockdown", set(cand) | set(bg))
lpos = {g: i for i, g in enumerate(lincs_genes)}
kdi = {g: i for i, g in enumerate(kd_ids)}
risk_kd = [g for g in cand if g in kdi]
print(f"LINCS knockdown: {KD.shape}; risk genes with KD = {len(risk_kd)}")

oe_ids, OE, _ = load_consensi("overexpression", set(cand))
oei = {g: i for i, g in enumerate(oe_ids)}
print(f"LINCS overexpression: {OE.shape}; risk genes with OE = {len(oe_ids)}")

# influence profiles for genes with KD data (risk + background)
seeds = risk_kd + [g for g in bg if g in kdi]
S = np.zeros((N, len(seeds)), dtype=np.float32)
for j, g in enumerate(seeds):
    S[idx[g], j] = 1.0
print(f"RWR for {len(seeds)} seeds ...")
PI = rwr(S)
spos = {g: j for j, g in enumerate(seeds)}

li_net = [g for g in lincs_genes if g in idx]
li_r = [lpos[g] for g in li_net]
li_n = [idx[g] for g in li_net]

# ============================================================ Validation 1
# Does network influence predict the MAGNITUDE of the observed knockdown response?
res = []
for g in seeds:
    m = np.array([x != g for x in li_net])
    inf = PI[li_n, spos[g]][m]
    obs = np.abs(KD[kdi[g]][li_r])[m]
    res.append(spearmanr(inf, obs).statistic)
res = np.array(res)

null = []
for _ in range(4000):
    a, b = np.random.choice(len(seeds), 2, replace=False)
    ga, gb = seeds[a], seeds[b]
    m = np.array([x != ga and x != gb for x in li_net])
    null.append(spearmanr(PI[li_n, spos[ga]][m], np.abs(KD[kdi[gb]][li_r])[m]).statistic)
null = np.array(null)

u = mannwhitneyu(res, null, alternative="greater")
auroc = u.statistic / (len(res) * len(null))
print(f"\n[V1] influence vs |observed KD z| : matched median rho={np.median(res):.4f}, "
      f"null median={np.median(null):.4f}, AUROC={auroc:.3f}, P={u.pvalue:.3e} (n={len(res)})")
np.save("results/_v1_matched.npy", res); np.save("results/_v1_null.npy", null)

# ============================================================ Validation 2
# Are significantly dysregulated genes concentrated in the top of the influence ranking?
dys = pd.read_csv("/tmp/lincs/data/consensi/signif/dysreg-knockdown.tsv", sep="\t")
dys = dys[dys["perturbagen"].isin(seeds)]
dysmap = dys.groupby("perturbagen")["entrez_gene_id"].apply(set).to_dict()

ors, ps, tab = [], [], np.zeros((2, 2))
for g in seeds:
    hits = dysmap.get(g, set()) & set(li_net)
    if len(hits) < 10:
        continue
    inf = PI[li_n, spos[g]]
    order = np.argsort(-inf)
    top = {li_net[i] for i in order[:200] if li_net[i] != g}
    rest = set(li_net) - top - {g}
    a = len(top & hits); b = len(top) - a
    c = len(rest & hits); d = len(rest) - c
    tab += np.array([[a, b], [c, d]])
    orv, pv = fisher_exact([[a, b], [c, d]], alternative="greater")
    ors.append(orv); ps.append(pv)
OR, P = fisher_exact(tab.astype(int), alternative="greater")
print(f"[V2] top-200 influenced genes enriched for experimentally dysregulated genes: "
      f"pooled OR={OR:.2f}, P={P:.3e}; per-gene median OR={np.median(ors):.2f}, "
      f"{np.mean(np.array(ps) < 0.05)*100:.0f}% of {len(ors)} genes individually significant")

# ============================================================ Validation 3
# Direct regulatory targets of the knocked-down gene show larger responses
mags_t, mags_o = [], []
for g in seeds:
    if g not in DG:
        continue
    tg = {t for t in DG.successors(g) if t in lpos and t != g}
    if len(tg) < 5:
        continue
    z = np.abs(KD[kdi[g]])
    mags_t.append(np.median([z[lpos[t]] for t in tg]))
    others = [x for x in li_net if x not in tg and x != g]
    mags_o.append(np.median(z[[lpos[x] for x in np.random.choice(others, 500, replace=False)]]))
u3 = mannwhitneyu(mags_t, mags_o, alternative="greater")
print(f"[V3] |KD z| of direct regulatory targets vs random genes: median "
      f"{np.median(mags_t):.3f} vs {np.median(mags_o):.3f}, P={u3.pvalue:.3e} (n={len(mags_t)} genes)")

# ============================================================ Directional test
ds = pd.read_csv("resources/crc_disease_signature.tsv", sep="\t").dropna()
ds["entrez"] = ds["entrez"].astype(int)
ds = ds[ds["entrez"].isin(lpos)].drop_duplicates("entrez")
dpos = [lpos[e] for e in ds["entrez"]]; ddir = ds["dir"].values.astype(float)
print(f"\nCRC disease-signature genes measured by LINCS: {len(dpos)}")

gdir = (risk.groupby("gene")["z_best"].mean())
rows = []
for g in cand:
    sym = ent2sym.get(g)
    z = gdir.get(sym, np.nan)
    d = "risk-increasing" if z > 0 else "protective"
    r = {}
    if g in kdi:
        r["kd_rho"] = spearmanr(KD[kdi[g]][dpos], ddir).statistic
    if g in oei:
        r["oe_rho"] = spearmanr(OE[oei[g]][dpos], ddir).statistic
    if r:
        rows.append({"entrez": g, "gene": sym, "twas_z": z, "direction": d, **r})
dt = pd.DataFrame(rows)
dt.to_csv("results/ko_direction_vs_crc_state.csv", index=False)

for col, lbl, alt in [("kd_rho", "knockdown", "less"), ("oe_rho", "overexpression", "greater")]:
    s = dt.dropna(subset=[col])
    a = s[s["direction"] == "risk-increasing"][col]
    b = s[s["direction"] == "protective"][col]
    if len(a) > 4 and len(b) > 4:
        uu = mannwhitneyu(a, b, alternative=alt)
        print(f"[Directional] {lbl} signature vs CRC state: risk-increasing median "
              f"{a.median():+.4f} (n={len(a)}) vs protective {b.median():+.4f} (n={len(b)}), "
              f"one-sided P={uu.pvalue:.4f}")

summary = {
    "v1_influence_vs_magnitude": {"auroc": float(auroc), "p": float(u.pvalue),
                                  "matched_median_rho": float(np.median(res)),
                                  "null_median_rho": float(np.median(null)), "n": int(len(res))},
    "v2_top_influence_enrichment": {"pooled_OR": float(OR), "p": float(P),
                                    "n_genes": int(len(ors)),
                                    "frac_individually_sig": float(np.mean(np.array(ps) < 0.05))},
    "v3_direct_targets": {"p": float(u3.pvalue), "median_target": float(np.median(mags_t)),
                          "median_random": float(np.median(mags_o)), "n": int(len(mags_t))},
}
json.dump(summary, open("results/ko_validation_summary.json", "w"), indent=2)
np.savez_compressed("results/lincs_experimental_signatures.npz",
                    kd_ids=np.array(kd_ids), KD=KD, oe_ids=np.array(oe_ids), OE=OE,
                    lincs_genes=np.array(lincs_genes))
print("\nDone.")
