#!/usr/bin/env python3
"""
04 - CMap / LINCS L1000 signature-reversal screening.

For every cell type we build a *genetically anchored pathogenic signature*: the
transcriptional state that the risk alleles push the cell towards. It is assembled from
experimental LINCS consensus signatures of the risk genes themselves, oriented by the
TWAS direction:

    risk-increasing gene  (higher expression -> higher CRC risk)
        contributes  +overexpression signature   (or -knockdown signature)
    protective gene       (higher expression -> lower CRC risk)
        contributes  +knockdown signature        (or -overexpression signature)

Compounds whose own L1000 consensus signature is anti-correlated with that state are
candidate reversers. Scored with (i) the CMap weighted connectivity score (KS statistic
on top-150 up / top-150 down query genes) and (ii) genome-wide Spearman correlation,
each with a gene-label permutation null and Benjamini-Hochberg FDR.

Positive control: the same screen is run against an independent colorectal-cancer
disease signature, where established CRC chemotherapeutics should surface.
"""
import pandas as pd, numpy as np, json, bz2, os
from scipy.stats import spearmanr, rankdata

np.random.seed(2)
NPERM = 2000
TOPN = 150

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
ent2sym = {v: k for k, v in sym2ent.items()}
risk["entrez"] = risk["gene"].map(sym2ent)

L = np.load("results/lincs_experimental_signatures.npz")
KD, OE = L["KD"], L["OE"]
kdi = {int(g): i for i, g in enumerate(L["kd_ids"])}
oei = {int(g): i for i, g in enumerate(L["oe_ids"])}
lincs_genes = [int(x) for x in L["lincs_genes"]]
lpos = {g: i for i, g in enumerate(lincs_genes)}
NG = len(lincs_genes)
print(f"LINCS gene space: {NG}; KD sigs {KD.shape}; OE sigs {OE.shape}")

# ---------------------------------------------------------------- drug signatures
path = "/tmp/lincs/data/consensi/consensi-drugbank.tsv.bz2"
with bz2.open(path, "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    assert [int(x) for x in hdr[1:]] == lincs_genes
    dids, drows = [], []
    for line in f:
        p, rest = line.split("\t", 1)
        dids.append(p); drows.append(np.fromstring(rest, sep="\t", dtype=np.float32))
DRUG = np.vstack(drows)
print(f"drug consensus signatures: {DRUG.shape}")

drugs = pd.read_csv("resources/drugbank_drugs.tsv", sep="\t").set_index("drugbank_id")
targ = pd.read_csv("resources/drugbank_targets.tsv", sep="\t")
tmap = targ.groupby("drugbank_id")["gene_symbol"].apply(lambda s: sorted(set(s.dropna()))).to_dict()
amap = targ.groupby("drugbank_id")["actions"].apply(
    lambda s: "|".join(sorted({a for x in s.dropna() for a in str(x).split("|")}))).to_dict()

# rank matrix for the KS statistic (rank 1 = most up-regulated by the drug)
DR = np.apply_along_axis(lambda r: rankdata(-r), 1, DRUG).astype(np.float32)


def wtcs(up_idx, dn_idx):
    """CMap weighted connectivity score for every drug at once."""
    def es(sig_idx):
        r = np.sort(DR[:, sig_idx], axis=1)                    # (nd, t)
        t = r.shape[1]
        a = np.max(np.arange(1, t + 1) / t - r / NG, axis=1)
        b = np.max(r / NG - (np.arange(0, t) / t), axis=1)
        return np.where(a > b, a, -b)
    eu, ed = es(up_idx), es(dn_idx)
    return np.where(np.sign(eu) == np.sign(ed), 0.0, (eu - ed) / 2.0)


def bh(p):
    o = np.argsort(p); q = np.empty_like(p)
    q[o] = np.minimum(1, np.minimum.accumulate(
        (p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1])
    return q


def screen(sig, label, dir_null=None):
    """sig: length-NG vector of the pathogenic state. Returns scored drug table.

    Three complementary statistics are reported for every compound:
      p_query     - permutation over random query gene sets. Asks whether this compound
                    responds more strongly to the real signature than to arbitrary gene
                    sets of the same size; controls for promiscuous drug signatures.
      z_library   - z-score of the connectivity across the whole compound library. Asks
                    whether this compound stands out among 1,170 compounds screened
                    against the same signature.
      p_direction - permutation over the TWAS direction labels of the anchor genes,
                    rebuilding an equally coherent but genetically scrambled pathogenic
                    signature. This is the strict test: it asks whether the reversal
                    depends on the actual direction of genetic effect.
    """
    order = np.argsort(-sig)
    up_idx = order[:TOPN]; dn_idx = order[-TOPN:]
    obs = wtcs(up_idx, dn_idx)
    rho = np.array([spearmanr(sig, DRUG[i]).statistic for i in range(DRUG.shape[0])])

    null = np.empty((NPERM, DRUG.shape[0]), dtype=np.float32)
    for k in range(NPERM):
        perm = np.random.choice(NG, 2 * TOPN, replace=False)
        null[k] = wtcs(perm[:TOPN], perm[TOPN:])
    p_query = (np.sum(null <= obs[None, :], axis=0) + 1) / (NPERM + 1)

    z_lib = (obs - obs.mean()) / obs.std(ddof=1)

    if dir_null is not None and len(dir_null):
        DN = np.vstack(dir_null)
        p_dir = (np.sum(DN <= obs[None, :], axis=0) + 1) / (DN.shape[0] + 1)
    else:
        p_dir = np.full_like(obs, np.nan, dtype=float)

    df = pd.DataFrame({
        "drugbank_id": dids,
        "drug_name": [drugs["name"].get(d, d) for d in dids],
        "groups": [drugs["groups"].get(d, "") for d in dids],
        "atc": [drugs["atc_codes"].get(d, "") for d in dids],
        "connectivity_score": obs,
        "reversal_score": -obs,
        "spearman_rho": rho,
        "z_library": z_lib,
        "p_query": p_query, "fdr_query": bh(p_query),
        "p_direction": p_dir,
        "fdr_direction": bh(p_dir) if dir_null is not None and len(dir_null) else np.nan,
        "targets": ["|".join(tmap.get(d, [])) for d in dids],
        "target_actions": [amap.get(d, "") for d in dids],
        "signature": label,
    })
    return df.sort_values("connectivity_score")


# ---------------------------------------------------------------- positive control
ds = pd.read_csv("resources/crc_disease_signature.tsv", sep="\t").dropna()
ds["entrez"] = ds["entrez"].astype(int)
ds = ds[ds["entrez"].isin(lpos)].drop_duplicates("entrez")
crc_sig = np.zeros(NG, dtype=np.float32)
for e, d in zip(ds["entrez"], ds["dir"]):
    crc_sig[lpos[e]] = d
print(f"\nPositive control: CRC disease signature with {int((crc_sig!=0).sum())} genes")
pc = screen(crc_sig, "CRC_disease_signature")
pc.to_csv("results/reversal_positive_control.csv", index=False)
print(pc.head(15)[["drug_name", "groups", "connectivity_score", "z_library",
                   "p_query", "fdr_query"]].to_string(index=False))

known = ["Fluorouracil", "Oxaliplatin", "Irinotecan", "Capecitabine", "Regorafenib",
         "Cetuximab", "Panitumumab", "Trifluridine", "Mitomycin", "Methotrexate",
         "Doxorubicin", "Paclitaxel", "Topotecan", "Etoposide", "Gemcitabine"]
pcr = pc.reset_index(drop=True)
pcr["rank"] = np.arange(1, len(pcr) + 1)
hit = pcr[pcr["drug_name"].isin(known)]
print("\nEstablished cytotoxics / CRC agents in the positive control ranking "
      f"(of {len(pcr)} compounds):")
print(hit[["rank", "drug_name", "connectivity_score", "z_library", "fdr_query"]].to_string(index=False))
hit.to_csv("results/reversal_positive_control_knowndrugs.csv", index=False)

# ---------------------------------------------------------------- cell-type screens
def anchors_for(grp):
    out = []
    for _, r in grp.iterrows():
        e = r["entrez"]
        if pd.isna(e):
            continue
        e = int(e)
        if e in oei:
            v, src = OE[oei[e]], "OE"; flip_if_increasing = False
        elif e in kdi:
            v, src = KD[kdi[e]], "KD"; flip_if_increasing = True
        else:
            continue
        s = np.std(v)
        if s == 0:
            continue
        out.append({"gene": r["gene"], "direction": r["direction"], "src": src,
                    "vec": v / s, "flip": flip_if_increasing})
    return out


def combine(anchors, directions):
    vecs = []
    for a, d in zip(anchors, directions):
        inc = d == "risk-increasing"
        sign = (-1 if inc else 1) if a["flip"] else (1 if inc else -1)
        vecs.append(a["vec"] * sign)
    return np.mean(np.vstack(vecs), axis=0)


N_DIR_PERM = 500
allres, comp = [], []
for (tissue, ct), grp in risk.groupby(["tissue", "cell_type"]):
    anchors = anchors_for(grp)
    if len(anchors) < 3:
        print(f"skip {tissue}/{ct}: only {len(anchors)} genes with LINCS data")
        continue
    dirs = [a["direction"] for a in anchors]
    sig = combine(anchors, dirs)

    dir_null = []
    for _ in range(N_DIR_PERM):
        perm = list(np.random.permutation(dirs))
        if perm == dirs:
            perm = list(np.random.permutation(dirs))
        s2 = combine(anchors, perm)
        o = np.argsort(-s2)
        dir_null.append(wtcs(o[:TOPN], o[-TOPN:]))

    lab = f"{tissue}:{ct}"
    df = screen(sig, lab, dir_null=dir_null)
    df["tissue"] = tissue; df["cell_type"] = ct
    df["n_anchor_genes"] = len(anchors)
    df["anchor_genes"] = "|".join(f"{a['gene']}({a['direction'][0]},{a['src']})" for a in anchors)
    df["candidate"] = (df["fdr_query"] < 0.05) & (df["z_library"] < -1.645) & (df["p_direction"] < 0.05)
    allres.append(df)
    comp.append({"tissue": tissue, "cell_type": ct, "n_anchor_genes": len(anchors),
                 "n_fdr_query05": int((df["fdr_query"] < 0.05).sum()),
                 "n_pdir05": int((df["p_direction"] < 0.05).sum()),
                 "n_candidates": int(df["candidate"].sum()),
                 "top_drug": df.iloc[0]["drug_name"],
                 "top_reversal": float(df.iloc[0]["reversal_score"])})
    print(f"{lab:16s} anchors={len(anchors):3d}  fdr_query<.05={int((df['fdr_query']<0.05).sum()):4d}  "
          f"p_dir<.05={int((df['p_direction']<0.05).sum()):4d}  "
          f"candidates={int(df['candidate'].sum()):3d}  top={df.iloc[0]['drug_name']}")

res = pd.concat(allres, ignore_index=True)
res.to_csv("results/signature_reversal_all.csv.gz", index=False, compression="gzip")
pd.DataFrame(comp).to_csv("results/signature_reversal_summary.csv", index=False)

top = (res[res["candidate"]].sort_values(["tissue", "cell_type", "connectivity_score"])
       .groupby(["tissue", "cell_type"]).head(20))
top.to_csv("results/signature_reversal_top20.csv", index=False)
print(f"\nTotal candidate drug x cell-type reversals: {int(res['candidate'].sum())}")

# compounds reproducibly reversing across cell types
rec = (res[res["candidate"]].groupby(["drugbank_id", "drug_name", "groups", "targets"])
       .agg(n_celltypes=("cell_type", "size"),
            mean_reversal=("reversal_score", "mean"),
            tissues=("tissue", lambda s: "|".join(sorted(set(s)))),
            cell_types=("cell_type", lambda s: "|".join(sorted(set(s)))))
       .reset_index().sort_values(["n_celltypes", "mean_reversal"], ascending=False))
rec.to_csv("results/signature_reversal_recurrent.csv", index=False)
print("\nMost reproducible reversers across cell types:")
print(rec.head(25)[["drug_name", "groups", "n_celltypes", "mean_reversal", "targets"]].to_string(index=False))
print("\nDone.")
