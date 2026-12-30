"""Open Targets Platform 26.12, one Parquet file per selected dataset."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

OT = Path(__file__).resolve().parents[1] / "data/OpenTargets/26.12"
URL = "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/"
TABLES = ["drug_mechanism_of_action", "drug_molecule", "clinical_indication",
          "target", "clinical_target", "disease"]


def download(name):
    path = OT / (name + ".parquet")
    if not path.exists():
        tmp = path.with_suffix(".partial")
        subprocess.run(["curl", "-fsSL", "--retry", "15", "--retry-all-errors", "--retry-delay", "5", "--max-time", "600",
                        URL + name + "/00000000.parquet", "-o", str(tmp)], check=True)
        with tmp.open("rb") as f:
            f.seek(-4, 2)
            if f.read() != b"PAR1":
                raise ValueError(name)
        tmp.replace(path)
    print(name, path.stat().st_size, flush=True)


if __name__ == "__main__":
    OT.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(download, TABLES))

