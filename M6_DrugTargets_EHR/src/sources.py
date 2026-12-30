"""Source-specific readers for locally supplied DrugBank and TTD snapshots."""
from collections import defaultdict
from pathlib import Path
import io
import sys
import xml.etree.ElementTree as ET
import zipfile

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def drugbank():
    rows = []
    ns = "{http://www.drugbank.ca}"
    with zipfile.ZipFile(ROOT / "DrugBank/xml_202511.zip") as outer:
        with zipfile.ZipFile(io.BytesIO(outer.read("drugbank_all_full_database.xml.zip"))) as inner:
            with inner.open("full database.xml") as xml:
                events = ET.iterparse(xml, events=("start", "end"))
                _, root = next(events)
                print("DrugBank", root.attrib["version"], root.attrib["exported-on"], flush=True)
                for event, drug in events:
                    if event != "end" or drug.tag != ns+"drug" or drug.find(ns+"groups") is None:
                        continue
                    mid = drug.findtext(ns+"drugbank-id[@primary='true']")
                    name = drug.findtext(ns+"name")
                    groups = "|".join(g.text for g in drug.findall("./{*}groups/{*}group"))
                    synonyms = "|".join(sorted({s.text for s in drug.findall("./{*}synonyms/{*}synonym") if s.text}))
                    indication = drug.findtext(ns+"indication")
                    for t in drug.findall("./{*}targets/{*}target"):
                        actions = "|".join(a.text for a in t.findall("./{*}actions/{*}action") if a.text)
                        for protein in t.findall(ns+"polypeptide"):
                            organism = protein.find(ns+"organism")
                            if organism is None or organism.get("ncbi-taxonomy-id") != "9606":
                                continue
                            rows.append((mid, name, protein.findtext(ns+"gene-name"), protein.get("id"),
                                         groups, actions, synonyms, indication, t.findtext(ns+"known-action")))
                    root.clear()
    return pd.DataFrame(rows, columns=["MolecularID", "Drug Brand Name", "Genes", "UniProt Accessions",
                                       "Max Phase", "action_type", "Synonyms", "indication", "known_action"])


def ttd():
    folder = ROOT / "TTD"
    def records(filename):
        with (folder / filename).open(encoding="utf8") as stream:
            for line in stream:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) >= 3:
                    yield fields

    targets, drugs, indications = defaultdict(dict), {}, []
    for tid, field, value, *extra in records("P1-01-TTD_target_download.txt"):
        if field in ("GENENAME", "TARGNAME", "TARGTYPE", "UNIPROID"):
            targets[tid][field] = value
        if field == "DRUGINFO" and extra:
            drugs[value] = extra[0]
    for mid, field, value, *_ in records("P1-02-TTD_drug_download.txt"):
        if field == "TRADNAME":
            drugs.setdefault(mid, value)
    mid = None
    for field, value, icd, *extra in records("P1-05-Drug_disease.txt"):
        if field == "TTDDRUID":
            mid = value
        elif field == "DRUGNAME":
            drugs.setdefault(mid, value)
        elif field == "INDICATI" and mid:
            indications.append((mid, value, icd, extra[0] if extra else ""))
    frame = pd.read_excel(folder / "P1-07-Drug-TargetMapping.xlsx", dtype=str, keep_default_na=False)
    frame = frame.rename(columns={"DrugID":"MolecularID", "Highest_status":"Max Phase", "MOA":"action_type"})
    for field, col in [("GENENAME","Genes"), ("TARGNAME","Targname"), ("TARGTYPE","Targtype"), ("UNIPROID","Uniproid")]:
        frame[col] = frame.TargetID.map({k:v.get(field, "") for k,v in targets.items()})
    frame["Drug Brand Name"] = frame.MolecularID.map(drugs)
    frame["MolecularBrandName"] = frame["Drug Brand Name"]
    disease = pd.DataFrame(indications, columns=["MolecularID","Disease","ICD","Phase"])
    if disease.empty or not frame.Genes.notna().any():
        raise ValueError("Check TTD file formats")
    return frame.merge(disease.drop_duplicates(), on="MolecularID", how="left")



def opentargets():
    from download_opentargets import OT, TABLES
    if (DATA / "python").is_dir():
        sys.path.append(str(DATA / "python"))
    import duckdb

    with duckdb.connect() as con:
        for table in TABLES:
            con.read_parquet(str(OT / (table + ".parquet"))).create_view(table)
        # Explode drug IDs and gene IDs independently. A mechanism can have many of both.
        return con.execute("""
            WITH mechanisms AS (
                SELECT DISTINCT m.drugId, g.targetId, actionType, targetType, mechanismOfAction
                FROM drug_mechanism_of_action
                CROSS JOIN unnest(chemblIds) AS m(drugId)
                CROSS JOIN unnest(targets) AS g(targetId)
            ), links AS (
                SELECT drugId, targetId, actionType, targetType, mechanismOfAction, c.maxClinicalStage,
                       CASE WHEN c.id IS NULL THEN 'mechanism'
                            WHEN m.drugId IS NULL THEN 'clinical' ELSE 'both' END AS ot_evidence
                FROM mechanisms m FULL JOIN clinical_target c USING(drugId,targetId)
            ), indications AS (
                SELECT i.drugId, string_agg(DISTINCT d.name || ' [' || i.maxClinicalStage || ']',
                       '|' ORDER BY d.name || ' [' || i.maxClinicalStage || ']') AS ot_indications
                FROM clinical_indication i JOIN disease d ON d.id=i.diseaseId GROUP BY i.drugId
            )
            SELECT DISTINCT l.drugId AS MolecularID, l.targetId AS EnsemblID,
                   t.approvedSymbol AS Genes, m.name AS "Drug Brand Name",
                   array_to_string(m.synonyms, '|') AS Synonyms,
                   l.actionType AS action_type, l.targetType AS Type, l.mechanismOfAction,
                   l.ot_evidence, l.maxClinicalStage AS ot_target_stage, i.ot_indications,
                   m.maximumClinicalStage AS ot_drug_stage,
                   CASE WHEN m.maximumClinicalStage='APPROVAL' THEN 'Approved'
                        ELSE replace(m.maximumClinicalStage, '_', ' ') END AS "Max Phase"
            FROM links l LEFT JOIN target t ON t.id=l.targetId
            LEFT JOIN drug_molecule m ON m.id=l.drugId
            LEFT JOIN indications i ON i.drugId=l.drugId
        """).df()

