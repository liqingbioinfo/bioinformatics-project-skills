"""Cache release-checked ChEMBL REST pages when a local SQLite dump is unavailable."""
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

CACHE = Path(__file__).resolve().parents[1] / "data" / "api37"
BASE = "https://www.ebi.ac.uk/chembl/api/data/"
FILTERS = {
    "mechanism": {},
    "drug_indication": {},
    "target": {"tax_id": 9606, "only": "target_chembl_id,target_type,target_components,tax_id"},
    "molecule": {"max_phase__gte": 1, "only": "molecule_chembl_id,pref_name,max_phase,molecule_synonyms"},
}


def request(endpoint, **params):
    url = BASE + endpoint + ".json?" + urlencode(params)
    raw = subprocess.check_output(["curl", "--compressed", "-fsSL", "--retry", "8", "--retry-all-errors", "--retry-delay", "4",
                                   "--max-time", "150", url])
    return json.loads(raw)


def page(key):
    name, offset = key
    path = CACHE / f"{name}-{offset}.json"
    if path.exists():
        return json.loads(path.read_bytes())
    if name == "target":
        rows = []
        for start in range(offset, offset+1000, 100):
            data = request(name, limit=100, offset=start, **FILTERS[name])
            rows.extend(data["targets"])
            if start + 100 >= data["page_meta"]["total_count"]:
                break
        data["targets"] = rows
        data["page_meta"].update(limit=1000, offset=offset)
    else:
        data = request(name, limit=1000, offset=offset, **FILTERS[name])
    meta = data["page_meta"]
    if meta["offset"] != offset or len(data[name+"s"]) != min(meta["limit"], meta["total_count"]-offset):
        raise ValueError(f"Incomplete response for {key}")
    path.write_text(json.dumps(data), encoding="utf8")
    print(name, offset, meta["total_count"], flush=True)
    return data


def fetch():
    CACHE.mkdir(exist_ok=True, parents=True)
    status = request("status")
    if status["chembl_db_version"] != "ChEMBL_37":
        raise ValueError("The API is not on release 37. Use the archived SQLite database.")
    with ThreadPoolExecutor(4) as pool:
        jobs = []
        for name, data in zip(FILTERS, pool.map(page, [(n, 0) for n in FILTERS])):
            meta = data["page_meta"]
            jobs.extend((name, i) for i in range(meta["limit"], meta["total_count"], meta["limit"]))
        for _ in pool.map(page, jobs):
            pass
    if request("status")["chembl_db_version"] != status["chembl_db_version"]:
        raise ValueError("Release changed during download")
    (CACHE / "status.json").write_text(json.dumps(status), encoding="utf8")


if __name__ == "__main__":
    fetch()
