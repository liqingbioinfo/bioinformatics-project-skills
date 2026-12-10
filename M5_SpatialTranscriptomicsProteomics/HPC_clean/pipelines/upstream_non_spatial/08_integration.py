#!/usr/bin/env python3
"""
08 - Integration: pathway context, an evidence-weighted target priority score, and the
     final gene-drug candidate table.
"""
import pandas as pd, numpy as np, json, pickle
from scipy.stats import hypergeom, rankdata

risk = pd.read_csv("results/risk_genes_harmonized.csv")
sym2ent = json.load(open("resources/gene_id_map.json"))["sym2ent"]
ent2sym = {v: k for k, v in sym2ent.items()}
risk["entrez"] = risk["gene"].map(sym2ent)
pw = pd.read_pickle("resources/pathways.pkl")


def bh(p):
    p = np.asarray(p, dtype=float); o = np.argsort(p); q = np.empty_like(p)
    q[o] = np.minimum(1, np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1])
    return q


# ---------------------------------------------------------------- pathway enrichment
universe = set()
pw_genes = []
for r in pw.itertuples(index=False):
    gs = set()
    for e in r.gene_list:
        try:
            gs.add(int(e))
        except Exception:
            pass
    pw_genes.append(gs); universe |= gs
pw = pw.assign(entrez_set=pw_genes)
U = len(universe)
print(f"pathway universe: {U} genes across {len(pw)} gene sets")

rows = []
for (tissue, ct), grp in risk.groupby(["tissue", "cell_type"]):
    mod = {int(e) for e in grp["entrez"].dropna()} & universe
    if len(mod) < 5:
        continue
    for r in pw.itertuples(index=False):
        k = len(mod & r.entrez_set)
        if k < 3:
            continue
        p = hypergeom.sf(k - 1, U, len(r.entrez_set), len(mod))
        rows.append({"tissue": tissue, "cell_type": ct, "pathway": r.name,
                     "source": r.source, "n_pathway": len(r.entrez_set),
                     "n_module": len(mod), "overlap": k, "p": p,
                     "genes": "|".join(sorted(ent2sym.get(g, str(g)) for g in mod & r.entrez_set))})
enr = pd.DataFrame(rows)
if len(enr):
    enr["fdr"] = enr.groupby(["tissue", "cell_type"])["p"].transform(bh)
    enr = enr.sort_values(["tissue", "cell_type", "p"])
    enr.to_csv("results/pathway_enrichment.csv", index=False)
    sig = enr[enr["fdr"] < 0.1]
    print(f"pathways at FDR<0.1: {len(sig)}")
    print(sig.groupby(["tissue", "cell_type"]).head(3)[
        ["tissue", "cell_type", "pathway", "overlap", "p", "fdr", "genes"]].to_string(index=False))

# ---------------------------------------------------------------- gene evidence table
imp = pd.read_csv("results/gene_ko_impact.csv")
mod = pd.read_csv("results/module_knockout_impact.csv")
drg = pd.read_csv("results/gene_druggability.csv")
tra = pd.read_csv("results/gene_tractability_score.csv")
dirc = pd.read_csv("results/ko_direction_vs_crc_state.csv")
prox = pd.read_csv("results/network_proximity_significant.csv")
pred = pd.read_csv("results/dti_predictions.csv")

g = drg[["gene", "direction", "required_action", "mean_z", "min_p", "n_ct", "tissues",
         "cell_types", "tier", "matched_approved_drugs", "approved_binders",
         "n_bindingdb_ligands"]].copy()
g = g.merge(imp[["gene", "ko_impact", "influence_reach", "degree_ppi", "out_degree_reg",
                 "n_dysreg", "is_articulation_point"]], on="gene", how="left")
g = g.merge(mod.groupby("gene")["tv_z"].max().rename("module_tv_z_max").reset_index(),
            on="gene", how="left")
g = g.merge(dirc[["gene", "kd_rho", "oe_rho"]], on="gene", how="left")
g = g.merge(tra[["gene", "tractability_z", "dist_to_druggable_proteome", "n_drugbank_drugs"]],
            on="gene", how="left")

# is any significantly proximal compound acting on this gene?
prox_genes = set()
for t in prox["targets"].dropna():
    prox_genes |= set(str(t).split("|"))
g["hit_by_proximal_compound"] = g["gene"].isin(prox_genes)
g["n_dti_predictions"] = g["gene"].map(pred.groupby("gene").size()).fillna(0).astype(int)


def rn(s, higher_is_better=True):
    s = pd.to_numeric(s, errors="coerce")
    v = s.fillna(s.median())
    r = rankdata(v if higher_is_better else -v) / len(v)
    return r


TIER_W = {"T1: approved drug, direction-matched": 1.0,
          "T2: approved drug binds target": 0.75,
          "T3: experimental ligand available": 0.5,
          "T4: no known ligand": 0.15}

g["s_genetic"] = 0.5 * rn(-np.log10(g["min_p"].clip(lower=1e-320))) + 0.5 * rn(g["n_ct"])
g["s_ko"] = (0.4 * rn(g["ko_impact"]) + 0.3 * rn(g["module_tv_z_max"]) +
             0.3 * rn(g["n_dysreg"]))
# direction consistency: for risk-increasing genes a NEGATIVE kd_rho is the desired sign
sgn = np.where(g["direction"] == "risk-increasing", -1.0, 1.0)
g["s_direction"] = rn(sgn * g["kd_rho"].fillna(0))
g["s_drug"] = 0.6 * g["tier"].map(TIER_W).fillna(0.15) + 0.25 * rn(-g["tractability_z"]) \
    + 0.15 * g["hit_by_proximal_compound"].astype(float)
g["priority_score"] = (0.35 * g["s_genetic"] + 0.25 * g["s_ko"] +
                       0.10 * g["s_direction"] + 0.30 * g["s_drug"])
g = g.sort_values("priority_score", ascending=False)
g.to_csv("results/integrated_gene_priority.csv", index=False)

print("\n================ TOP 30 PRIORITISED TARGETS ================")
print(g.head(30)[["gene", "direction", "n_ct", "min_p", "tier", "ko_impact",
                  "module_tv_z_max", "tractability_z", "priority_score",
                  "matched_approved_drugs"]].to_string(index=False))

# ---------------------------------------------------------------- gene-drug table
rev = pd.read_csv("results/signature_reversal_all.csv.gz")
cand = rev[rev["candidate"]].copy()

pairs = []
targ = pd.read_csv("resources/drugbank_targets.tsv", sep="\t")
drugs_meta = pd.read_csv("resources/drugbank_drugs.tsv", sep="\t").set_index("drugbank_id")
INHIB = {"inhibitor", "antagonist", "blocker", "inverse agonist", "negative modulator",
         "suppressor", "inactivator", "antisense oligonucleotide", "degradation"}
ACTIV = {"agonist", "activator", "inducer", "positive modulator", "potentiator",
         "stimulator", "partial agonist"}
for r in targ.itertuples(index=False):
    s = r.gene_symbol
    if not isinstance(s, str) or s not in set(g["gene"]):
        continue
    acts = {x.strip().lower() for x in str(r.actions).split("|")} if isinstance(r.actions, str) else set()
    cls = "inhibitory" if acts & INHIB else ("activating" if acts & ACTIV else "unknown")
    req = g.loc[g["gene"] == s, "required_action"].iat[0]
    pairs.append({"gene": s, "drugbank_id": r.drugbank_id,
                  "drug_name": drugs_meta["name"].get(r.drugbank_id, r.drugbank_id),
                  "groups": drugs_meta["groups"].get(r.drugbank_id, ""),
                  "action_class": cls, "required_action": req,
                  "direction_match": cls == req})
gd = pd.DataFrame(pairs)
gd = gd.merge(g[["gene", "direction", "min_p", "n_ct", "priority_score", "tier"]],
              on="gene", how="left")
gd["reversal_candidate"] = gd["drug_name"].isin(set(cand["drug_name"]))
gd["proximal"] = gd["drug_name"].isin(set(prox["drug_name"]))
gd["evidence_layers"] = (gd["direction_match"].astype(int) +
                         gd["reversal_candidate"].astype(int) +
                         gd["proximal"].astype(int) +
                         gd["groups"].astype(str).str.contains("approved").astype(int))
gd = gd.sort_values(["evidence_layers", "priority_score"], ascending=False)
gd.to_csv("results/gene_drug_candidates.csv", index=False)

print("\n================ GENE-DRUG CANDIDATES (>=3 evidence layers) ================")
print(gd[gd["evidence_layers"] >= 3].head(40)[
    ["gene", "direction", "drug_name", "groups", "action_class", "direction_match",
     "reversal_candidate", "proximal", "n_ct", "min_p"]].to_string(index=False))
print(f"\ntotal gene-drug pairs: {len(gd)}; direction-matched: {gd['direction_match'].sum()}; "
      f">=3 layers: {(gd['evidence_layers']>=3).sum()}")
print("\nDone.")
