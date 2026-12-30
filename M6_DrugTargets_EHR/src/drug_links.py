"""Rebuild gene–drug evidence from the March 2025 workbook and ChEMBL 37."""
import argparse
from pathlib import Path
import json
import sqlite3
from contextlib import closing

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BOOK = ROOT / "data/Proteins_Drugs_20250321.xlsx"
DB = ROOT / "data/chembl37/chembl_37.db"
SOURCES = ("ChEMBL", "DB", "TTD", "OpenTargets")
LABEL = "Drug Indications (DailyMed or ATC)"
TRIAL = "Drug Indications (ClinicalTrials)"
KEY = ["Genes", "MolecularID"]
CANCER = "Commercial CancerDrug"


def baseline(book):
    with pd.ExcelFile(book, engine="openpyxl") as excel:
        frames = {}
        for source in SOURCES:
            frame = excel.parse(source, dtype=str, keep_default_na=False)
            if source == "ChEMBL":
                frame = frame[frame.Genes.str.strip() == frame.MOA_GENE.str.strip()]
            frames[source] = frame.loc[:, ~frame.columns.str.startswith("Unnamed:")].copy()
    return frames


def sql_rows(db):
    with closing(sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True)) as conn:
        versions = {row[0] for row in conn.execute("SELECT name FROM version")}
        if "ChEMBL_37" not in versions:
            raise ValueError(f"Missing ChEMBL_37 in version table: {versions}")
        mechanism = pd.read_sql_query("""
            SELECT DISTINCT m.chembl_id AS MolecularID, m.pref_name AS "Drug Brand Name",
                m.max_phase AS "Max Phase", dm.action_type, t.chembl_id AS target_chembl_id,
                t.target_type AS Type, cs.accession AS "UniProt Accessions",
                s.component_synonym AS Genes, COALESCE(p.chembl_id,m.chembl_id) AS ParentID
            FROM drug_mechanism dm
            JOIN molecule_dictionary m ON dm.molregno=m.molregno
            JOIN target_dictionary t ON t.tid=dm.tid
            JOIN target_components tc ON tc.tid=t.tid
            JOIN component_sequences cs ON cs.component_id=tc.component_id
            JOIN component_synonyms s ON s.component_id=cs.component_id
            LEFT JOIN molecule_hierarchy h ON h.molregno=m.molregno
            LEFT JOIN molecule_dictionary p ON p.molregno=h.parent_molregno
            WHERE t.tax_id=9606 AND cs.component_type='PROTEIN'
              AND s.syn_type='GENE_SYMBOL' AND m.max_phase>=1
        """, conn)
        synonyms = pd.read_sql_query("""
            SELECT DISTINCT m.chembl_id AS MolecularID, s.synonyms AS synonym
            FROM molecule_synonyms s JOIN molecule_dictionary m ON m.molregno=s.molregno
            WHERE m.molregno IN (SELECT molregno FROM drug_mechanism)
        """, conn)
        indications = pd.read_sql_query("""
            SELECT COALESCE(p.chembl_id,m.chembl_id) AS ParentID, d.drugind_id,
                   COALESCE(d.mesh_heading,d.efo_term) AS term, r.ref_type
            FROM drug_indication d JOIN molecule_dictionary m ON m.molregno=d.molregno
            LEFT JOIN molecule_hierarchy h ON h.molregno=d.molregno
            LEFT JOIN molecule_dictionary p ON p.molregno=h.parent_molregno
            LEFT JOIN indication_refs r ON r.drugind_id=d.drugind_id
        """, conn)
    return mechanism, synonyms, indications


def api_rows():
    from fetch_chembl37 import CACHE

    if json.loads((CACHE / "status.json").read_bytes())["chembl_db_version"] != "ChEMBL_37":
        raise ValueError("Expected ChEMBL 37")

    def records(name, key):
        def read(offset):
            return json.loads((CACHE / f"{name}-{offset}.json").read_bytes())
        meta = read(0)["page_meta"]
        seen = set()
        for offset in range(0, meta["total_count"], meta["limit"]):
            for row in read(offset)[name+"s"]:
                if row[key] in seen:
                    raise ValueError(f"Duplicate {name} identifier {row[key]}")
                seen.add(row[key])
                yield row
        if len(seen) != meta["total_count"]:
            raise ValueError(f"Incomplete {name} cache")

    molecules = {r["molecule_chembl_id"]: r for r in records("molecule", "molecule_chembl_id")}
    targets = {r["target_chembl_id"]: r for r in records("target", "target_chembl_id")}
    links, names, indications = [], [], []
    for r in records("mechanism", "mec_id"):
        mid, tid = r["molecule_chembl_id"], r["target_chembl_id"]
        if mid not in molecules or tid not in targets:
            continue
        m, t = molecules[mid], targets[tid]
        if str(t["tax_id"]) != "9606":
            raise ValueError(tid)
        names.extend((mid, s["molecule_synonym"]) for s in m["molecule_synonyms"])
        for component in t["target_components"]:
            if component["component_type"] != "PROTEIN":
                continue
            for s in component["target_component_synonyms"]:
                if s["syn_type"] == "GENE_SYMBOL":
                    links.append((mid, m["pref_name"], m["max_phase"], r["action_type"],
                                  tid, t["target_type"], component["accession"],
                                  s["component_synonym"], r["parent_molecule_chembl_id"] or mid))
    for r in records("drug_indication", "drugind_id"):
        for ref in r["indication_refs"] or [{}]:
            indications.append((r["parent_molecule_chembl_id"] or r["molecule_chembl_id"],
                                r["drugind_id"], r["mesh_heading"] or r["efo_term"], ref.get("ref_type")))
    return (pd.DataFrame(links, columns=["MolecularID", "Drug Brand Name", "Max Phase",
            "action_type", "target_chembl_id", "Type", "UniProt Accessions", "Genes", "ParentID"]),
            pd.DataFrame(names, columns=["MolecularID", "synonym"]),
            pd.DataFrame(indications, columns=["ParentID", "drugind_id", "term", "ref_type"]))


def combine(values):
    return "|".join(sorted(set(values.dropna()) - {""}))


def refresh(rows, old):
    links, names, indications = rows
    if any(x.empty for x in (links, indications)):
        raise ValueError("Missing ChEMBL evidence")
    links = links.drop_duplicates().copy()
    links["MOA_GENE"] = links.Genes
    links["Max Phase"] = pd.to_numeric(links["Max Phase"]).map("{:g}".format)
    links["Synonyms"] = links.MolecularID.map(names.groupby("MolecularID").synonym.agg(combine))
    links["DrugResouces"] = "ChEMBL"
    flags = old.groupby("MolecularID")[CANCER].agg(combine)
    links[CANCER] = links.MolecularID.map(flags[~flags.str.contains("|", regex=False)])
    refs = indications.ref_type.fillna("").str.upper()
    label = refs.isin(["DAILYMED", "ATC"])
    trial = refs.eq("CLINICALTRIALS") & ~indications.drugind_id.isin(indications.loc[label, "drugind_id"])
    for col, mask in [(LABEL, label), (TRIAL, trial), ("Other indications", ~(label | refs.eq("CLINICALTRIALS")))]:
        terms = indications[mask].groupby("ParentID").term.agg(combine)
        links[col] = links.ParentID.map(terms)
    return links


def harmonize(source, frame):
    data = frame.copy().fillna("")
    for col in KEY:
        data[col] = data[col].str.strip()
    data["Source"] = source
    if source == "TTD":
        data["TargetGenes"] = data.Genes
        data = data.assign(Genes=data.Genes.str.split(";")).explode("Genes", ignore_index=True)
        data["Genes"] = data.Genes.str.strip()
    if source == "TTD" or (source == "DB" and "indication_scispacy" in data):
        phase = data["Phase"].replace("", pd.NA).fillna(data["Max Phase"]) if source=="TTD" else data["Max Phase"]
        approved = phase.str.contains(r"(?i)\bapproved\b", na=False)
        terms = data["Disease" if source == "TTD" else "indication_scispacy"]
        data[LABEL] = terms.where(approved, "")
        data[TRIAL] = terms.where(~approved & phase.str.match(r"(?i)(phase [1-4]|clinical trial|investigational)"), "")
        if source == "TTD":
            data["Synonyms"] = data.MolecularBrandName
    if source == "OpenTargets" and "IsApproved" in data:
        data["Max Phase"] = data.IsApproved.str.lower().map({"true": "Approved"}).fillna("")
    if source == "ChEMBL":
        data["MOA_GENE"] = data.Genes
        data["Genes"] = data.Genes.str.split("|", regex=False)
        data = data.explode("Genes", ignore_index=True)
        data["Genes"] = data.Genes.str.strip()
    return data.rename(columns={CANCER: "NCI Cancer Drugs"})


def build(mode="sqlite", book=BOOK, db=DB):
    frames = baseline(book)
    prior_frames = frames.copy()
    old = frames["ChEMBL"]
    if mode != "baseline":
        frames["ChEMBL"] = refresh({"sqlite": lambda: sql_rows(db), "api": api_rows}[mode](), old)
        from sources import drugbank, ttd, opentargets
        frames.update(DB=drugbank(), TTD=ttd(), OpenTargets=opentargets())
        for src in ("DB", "TTD", "OpenTargets"):
            df = frames[src]
            df["DrugResouces"] = "DrugBank" if src == "DB" else src
            flags = prior_frames[src].groupby("MolecularID")[CANCER].agg(combine)
            df[CANCER] = df.MolecularID.map(flags[~flags.str.contains("|", regex=False)])
    merged = pd.concat([harmonize(k, v) for k, v in frames.items()], ignore_index=True).fillna("")
    bad = merged[KEY].eq("").any(axis=1)
    out = ROOT / "outputs" / mode
    out.mkdir(parents=True, exist_ok=True)
    merged[bad].to_csv(out / "missing_keys.csv", index=False)
    unresolved = ~merged.Genes.str.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9.-]*")
    merged[~bad & unresolved].to_csv(out / "unresolved_labels.csv", index=False)
    evidence = merged[~bad & ~unresolved].drop_duplicates()
    print("Unresolved labels", (~bad & unresolved).sum())
    if set(evidence.Source) != set(SOURCES):
        raise ValueError("Missing a source")
    pairs = evidence.groupby(KEY).Source.agg(combine).reset_index()
    pairs["SourceCount"] = pairs.Source.str.count(r"\|") + 1
    prior = harmonize("ChEMBL", old)[KEY].drop_duplicates()
    prior = prior[prior.Genes.str.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9.-]*") & prior.MolecularID.ne("")]
    current = evidence.loc[evidence.Source == "ChEMBL", KEY].drop_duplicates()
    delta = prior.merge(current, how="outer", indicator=True, on=KEY)
    delta["_merge"] = delta["_merge"].map({"left_only":"removed", "right_only":"added", "both":"retained"})
    delta.rename(columns={"_merge":"Change"}).to_csv(out / "chembl_changes.csv", index=False)
    comparisons = []
    for src in SOURCES:
        before = harmonize(src, prior_frames[src])
        before = before[before.Genes.str.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9.-]*") & before.MolecularID.ne("")]
        after = evidence[evidence.Source.eq(src)]
        diff = before[KEY].drop_duplicates().merge(after[KEY].drop_duplicates(), on=KEY, how="outer", indicator=True)
        diff["Source"] = src
        diff["Change"] = diff.pop("_merge").map({"left_only":"removed","right_only":"added","both":"retained"})
        comparisons.append(diff)
    changes = pd.concat(comparisons)
    changes.to_csv(out / "source_changes.csv", index=False)
    print(changes.groupby(["Source","Change"], observed=True).size().unstack(fill_value=0))
    pairs.to_csv(out / "pairs.csv", index=False)
    cols = ["Source", *KEY, "Drug Brand Name", "Synonyms", "Max Phase", "action_type",
            LABEL, TRIAL, "NCI Cancer Drugs", "DrugResouces"]
    evidence = evidence[cols + [c for c in evidence if c not in cols]]
    evidence.to_csv(out / "evidence.tmp", index=False)
    (out / "evidence.tmp").replace(out / "evidence.csv")
    print(mode, "unique pairs", len(pairs), "missing keys", bad.sum())
    print(evidence.drop_duplicates(["Source", *KEY]).groupby("Source").size())
    print(delta["_merge"].value_counts())
    return evidence


def load_links():
    for mode in ("sqlite", "api", "baseline"):
        path = ROOT / "outputs" / mode / "evidence.csv"
        if path.is_file():
            print("Using", path)
            return pd.read_csv(path, dtype=str, keep_default_na=False)
    raise FileNotFoundError("Run notebook 0 or drug_links.py first")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["sqlite", "api", "baseline"], default="sqlite")
    parser.add_argument("--db", type=Path, default=DB)
    args = parser.parse_args()
    build(args.mode, db=args.db)
