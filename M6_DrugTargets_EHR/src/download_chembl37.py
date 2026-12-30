"""Download the EBI SQLite release in resumable ranges, verify SHA-256, then extract."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import shutil
import subprocess
import tarfile
import time

ROOT = Path(__file__).resolve().parents[1] / "data" / "chembl37"
ARCHIVE = ROOT / "chembl_37_sqlite.tar.gz"
DB = ROOT / "chembl_37.db"
URL = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/" + ARCHIVE.name
SHA = "33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281"
SIZE = 5764252857
CHUNK = 4 * 1024**2


def download(i):
    path = ROOT / f"part{i:04}"
    start = i * CHUNK
    end = min(start + CHUNK, SIZE)
    for attempt in range(20):
        offset = path.stat().st_size if path.exists() else 0
        if offset == end - start:
            return path
        if offset > end - start:
            raise ValueError(f"Oversized part {path}")
        with path.open("ab") as out:
            result = subprocess.run(["curl", "-fsSL", "--connect-timeout", "30", "--max-time", "180",
                                     "--range", f"{start+offset}-{end-1}", URL], stdout=out)
        if result.returncode == 0 and path.stat().st_size == end - start:
            return path
        time.sleep(attempt + 1)
    raise RuntimeError(f"Retry download for {path}")


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    if not ARCHIVE.exists():
        with ThreadPoolExecutor(6) as pool, ARCHIVE.with_suffix(".tmp").open("wb") as out:
            for i, part in enumerate(pool.map(download, range((SIZE+CHUNK-1)//CHUNK))):
                with part.open("rb") as stream:
                    shutil.copyfileobj(stream, out)
                if i % 10 == 0:
                    print(out.tell(), "of", SIZE, flush=True)
        ARCHIVE.with_suffix(".tmp").replace(ARCHIVE)
    with ARCHIVE.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SHA:
            raise ValueError("EBI archive checksum mismatch")
    print("SHA-256 verified", flush=True)
    for i in range((SIZE+CHUNK-1)//CHUNK):
        (ROOT / f"part{i:04}").unlink(missing_ok=True)
    if DB.exists():
        return
    with tarfile.open(ARCHIVE, "r|gz") as tar:
        for entry in tar:
            if entry.isfile() and Path(entry.name).name == DB.name:
                with tar.extractfile(entry) as src, DB.with_suffix(".tmp").open("wb") as out:
                    shutil.copyfileobj(src, out, 1024**2)
                DB.with_suffix(".tmp").replace(DB)
                print(DB, flush=True)
                return
    raise ValueError("Missing SQLite file")


if __name__ == "__main__":
    main()
