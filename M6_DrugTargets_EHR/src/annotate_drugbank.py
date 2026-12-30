"""Run the original scispaCy BC5CDR extractor and compare exact ChEMBL IDs."""
from collections import defaultdict
from pathlib import Path
import csv
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/sqlite"


def annotate(drugs):
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    import scispacy
    import spacy
    nlp = spacy.load("en_ner_bc5cdr_md")
    print("scispaCy", scispacy.__version__, "spaCy", spacy.__version__, "BC5CDR", nlp.meta["version"])
    texts = sorted(set(drugs.values()) - {""})
    terms = {"": ("", "")}
    for i, doc in enumerate(nlp.pipe(texts, batch_size=32)):
        assert doc.text == texts[i]
        all_terms = "".join(";" + ent.text for ent in doc.ents)
        diseases = "; ".join(dict.fromkeys(ent.text for ent in doc.ents if ent.label_ == "DISEASE"))
        terms[doc.text] = (all_terms, diseases)
    assert len(terms) == len(texts)+1
    with (OUT/"drugbank_scispacy.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["MolecularID", "indication", "indication_scispacy", "scispacy_diseases"])
        for mid, text in sorted(drugs.items()):
            writer.writerow([mid, text, *terms[text]])
    print("Distinct texts", len(texts), "Drug IDs", len(drugs), "with text", sum(bool(t) for t in drugs.values()),
          "with entities", sum(bool(terms[t][0]) for t in drugs.values()), "with diseases", sum(bool(terms[t][1]) for t in drugs.values()))


def compare(genes, names):
    a, b = genes["ChEMBL"], genes["OpenTargets"]
    with (OUT/"chembl_opentargets_overlap.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["MolecularID","Coverage","ChEMBL name","Open Targets name","Shared gene count",
                         "ChEMBL-only gene count","Open Targets-only gene count","Shared genes",
                         "ChEMBL-only genes","Open Targets-only genes","Gene lists match"])
        for mid in sorted(a.keys() | b.keys()):
            x, y = a.get(mid,set()), b.get(mid,set())
            coverage = "Both" if x and y else ("ChEMBL only" if x else "Open Targets only")
            sets = (x & y, x-y, y-x)
            writer.writerow([mid, coverage, names.get(("ChEMBL",mid)), names.get(("OpenTargets",mid)),
                             *map(len, sets), *("|".join(sorted(s)) for s in sets), ("Yes" if x==y else "No") if x and y else None])
    print("Shared drugs", len(a.keys() & b.keys()), "shared pairs", sum(len(a[m] & b[m]) for m in a.keys() & b.keys()))


if __name__ == "__main__":
    drugs, names = {}, {}
    genes = {source: defaultdict(set) for source in ("ChEMBL", "OpenTargets")}
    with (OUT/"evidence.csv").open(encoding="utf8", newline="") as f:
        for row in csv.DictReader(f):
            source, mid = row["Source"], row["MolecularID"]
            if source == "DB":
                assert drugs.setdefault(mid, row["indication"]) == row["indication"]
            elif source in genes:
                names[source,mid] = row["Drug Brand Name"]
                genes[source][mid].add(row["Genes"])
    compare(genes, names)
    annotate(drugs)

