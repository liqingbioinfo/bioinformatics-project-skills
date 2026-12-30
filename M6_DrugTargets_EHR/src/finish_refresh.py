"""Finish the local SQLite refresh after the download process exits."""
import subprocess
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent
DB = SRC.parent / "data/chembl37/chembl_37.db"


def run(*args):
    subprocess.run([sys.executable, "-u", *args], check=True, cwd=SRC)


if __name__ == "__main__":
    if not DB.exists():
        run("download_chembl37.py")
    run("drug_links.py", "--mode", "sqlite")
    run("validate.py", "sqlite")

