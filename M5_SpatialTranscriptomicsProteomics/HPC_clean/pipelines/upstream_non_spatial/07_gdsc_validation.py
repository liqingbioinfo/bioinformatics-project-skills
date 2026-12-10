#!/usr/bin/env python3
"""
07 - Pharmacological validation in colorectal cancer cell lines (GDSC / CCLE).

Tests
  A  Do the compounds nominated by the signature-reversal and network-proximity screens
     show greater potency in colorectal lines than the rest of the GDSC library
     (lineage-selectivity, lnIC50 in CRC lines minus all other lineages)?
  B  Is the reversal score itself correlated with CRC selectivity across all matched
     compounds (a dose-response of the prediction, not just a threshold)?
  C  For risk genes measured in CCLE, does target expression track sensitivity to the
     drugs that hit them, in the direction the genetics predicts?
"""
import pandas as pd, numpy as np, json, re
from scipy.stats import mannwhitneyu, spearmanr

np.random.seed(6)
CDR = "/tmp/DeepCDR/data"

ic = pd.read_csv(f"{CDR}/CCLE/GDSC_IC50.csv", index_col=0)
ann = pd.read_csv(f"{CDR}/CCLE/Cell_lines_annotations_20181226.txt", sep="\t")
dl = pd.read_csv(f"{CDR}/GDSC/1.Drug_listMon Jun 24 09_00_55 2019.csv")
expr = pd.read_csv(f"{CDR}/CCLE/genomic_expression_561celllines_697genes_demap_features.csv",
                   index_col=0)

crc_lines = sorted(set(ann.loc[ann["Site_Primary"].astype(str).str.contains(
    "large_intestine", case=False, na=False), "depMapID"].dropna()) & set(ic.columns))
other_lines = [c for c in ic.columns if c not in crc_lines]
print(f"GDSC matrix {ic.shape}; CRC lines {len(crc_lines)}; other lineages {len(other_lines)}")

ic.index = [str(i).replace("GDSC:", "") for i in ic.index]
dl["drug_id"] = dl["drug_id"].astype(str)
dl = dl[dl["drug_id"].isin(ic.index)].copy()
print(f"GDSC compounds with annotation and IC50: {len(dl)}")


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


name2gdsc = {}
for r in dl.itertuples(index=False):
    for nm in [r.Name] + ([] if pd.isna(r.Synonyms) else str(r.Synonyms).split(",")):
        n = norm(nm)
        if n:
            name2gdsc.setdefault(n, r.drug_id)

sel = pd.DataFrame({
    "drug_id": dl["drug_id"].values,
    "gdsc_name": dl["Name"].values,
    "gdsc_targets": dl["Targets"].values,
    "target_pathway": dl["Target pathway"].values,
})
sel["mean_crc"] = [ic.loc[d, crc_lines].astype(float).mean() for d in sel["drug_id"]]
sel["mean_other"] = [ic.loc[d, other_lines].astype(float).mean() for d in sel["drug_id"]]
sel["n_crc"] = [ic.loc[d, crc_lines].notna().sum() for d in sel["drug_id"]]
sel["crc_selectivity"] = sel["mean_crc"] - sel["mean_other"]   # negative = more potent in CRC
sel = sel[sel["n_crc"] >= 20].copy()
print(f"compounds with >=20 CRC measurements: {len(sel)}")

# ---------------------------------------------------------------- nominations
rev = pd.read_csv("results/signature_reversal_all.csv.gz")
prox = pd.read_csv("results/network_proximity_significant.csv") \
    if __import__("os").path.exists("results/network_proximity_significant.csv") else pd.DataFrame()

rev_cand = rev[rev["candidate"]]
nom_names = set(rev_cand["drug_name"].map(norm))
if len(prox):
    nom_prox = set(prox["drug_name"].map(norm))
else:
    nom_prox = set()

best_rev = (rev.groupby("drug_name")["reversal_score"].max().rename("best_reversal")
            .reset_index())
best_rev["key"] = best_rev["drug_name"].map(norm)
sel["key"] = sel["gdsc_name"].map(norm)
sel = sel.merge(best_rev[["key", "best_reversal"]], on="key", how="left")
sel["nominated_reversal"] = sel["key"].isin(nom_names)
sel["nominated_proximity"] = sel["key"].isin(nom_prox)
sel["nominated_any"] = sel["nominated_reversal"] | sel["nominated_proximity"]
sel.to_csv("results/gdsc_selectivity.csv", index=False)

print(f"\nGDSC compounds matched to a LINCS-screened compound: {sel['best_reversal'].notna().sum()}")
print(f"nominated by reversal: {sel['nominated_reversal'].sum()}; "
      f"by proximity: {sel['nominated_proximity'].sum()}; either: {sel['nominated_any'].sum()}")

out = {}
for col in ["nominated_reversal", "nominated_proximity", "nominated_any"]:
    a = sel.loc[sel[col], "crc_selectivity"].dropna()
    b = sel.loc[~sel[col], "crc_selectivity"].dropna()
    if len(a) >= 5 and len(b) >= 5:
        u = mannwhitneyu(a, b, alternative="less")
        auroc = 1 - u.statistic / (len(a) * len(b))
        print(f"[A] {col}: median CRC-selectivity {a.median():+.3f} (n={len(a)}) vs "
              f"{b.median():+.3f} (n={len(b)}), one-sided P={u.pvalue:.4f}, AUROC={auroc:.3f}")
        out[col] = {"median_nominated": float(a.median()), "median_other": float(b.median()),
                    "p": float(u.pvalue), "auroc": float(auroc),
                    "n_nominated": int(len(a)), "n_other": int(len(b))}

m = sel.dropna(subset=["best_reversal", "crc_selectivity"])
if len(m) >= 10:
    r = spearmanr(m["best_reversal"], m["crc_selectivity"])
    print(f"[B] reversal score vs CRC selectivity across {len(m)} matched compounds: "
          f"rho={r.statistic:+.3f}, P={r.pvalue:.4f} (negative rho = stronger predicted "
          f"reversal goes with greater CRC potency)")
    out["reversal_vs_selectivity"] = {"rho": float(r.statistic), "p": float(r.pvalue),
                                      "n": int(len(m))}

# ---------------------------------------------------------------- Test C
risk = pd.read_csv("results/risk_genes_harmonized.csv")
gene_dir = risk.groupby("gene")["z_best"].mean()
shared = sorted(set(expr.columns) & set(gene_dir.index))
crc_expr_lines = [c for c in crc_lines if c in expr.index]
print(f"\n[C] risk genes measured in CCLE: {len(shared)}; CRC lines with expression: "
      f"{len(crc_expr_lines)}")

rows = []
for r in sel.itertuples(index=False):
    tg = {t.strip() for t in str(r.gdsc_targets).split(",")}
    hit = tg & set(shared)
    for g in hit:
        y = ic.loc[r.drug_id, crc_expr_lines].astype(float)
        x = expr.loc[crc_expr_lines, g].astype(float)
        ok = y.notna() & x.notna()
        if ok.sum() < 15:
            continue
        rr = spearmanr(x[ok], y[ok])
        rows.append({"gene": g, "twas_z": float(gene_dir[g]),
                     "direction": "risk-increasing" if gene_dir[g] > 0 else "protective",
                     "gdsc_name": r.gdsc_name, "gdsc_targets": r.gdsc_targets,
                     "n_lines": int(ok.sum()),
                     "rho_expr_vs_lnIC50": rr.statistic, "p": rr.pvalue})
tc = pd.DataFrame(rows)
tc.to_csv("results/gdsc_target_expression_sensitivity.csv", index=False)
if len(tc):
    print(tc.sort_values("p").head(15).to_string(index=False))
    ri = tc[tc["direction"] == "risk-increasing"]["rho_expr_vs_lnIC50"]
    if len(ri) >= 5:
        from scipy.stats import wilcoxon
        w = wilcoxon(ri, alternative="less")
        print(f"[C] risk-increasing targets: median rho={ri.median():+.3f} (n={len(ri)}), "
              f"one-sided Wilcoxon P={w.pvalue:.4f} "
              f"(negative = higher target expression -> greater sensitivity)")
        out["target_expression_dependence"] = {"median_rho": float(ri.median()),
                                               "p": float(w.pvalue), "n": int(len(ri))}
else:
    print("[C] no GDSC compound annotated against a CCLE-measured risk gene")

json.dump(out, open("results/gdsc_validation.json", "w"), indent=2)
print("\nDone.")
