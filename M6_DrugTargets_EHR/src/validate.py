"""Check output keys, source comparisons, and the SQL/API concordance when available."""
from pathlib import Path
import argparse
import pandas as pd

from drug_links import ROOT, SOURCES, KEY


def read(folder, file):
    return pd.read_csv(folder / file, dtype=str, keep_default_na=False)


def validate(mode):
    folder = ROOT / "outputs" / mode
    pairs = read(folder, "pairs.csv")
    links = read(folder, "evidence.csv")
    changes = read(folder, "source_changes.csv")
    assert set(links.Source) == set(SOURCES)
    assert not pairs.duplicated(KEY).any()
    assert not links[KEY].eq("").any().any()
    assert not links.duplicated().any()
    assert not changes.duplicated(["Source", *KEY]).any()
    source_keys = ["Source", *KEY]
    current = changes.loc[changes.Change != "removed", source_keys]
    assert set(map(tuple, current.values)) == set(map(tuple, links[source_keys].values))
    expected = links.groupby(KEY).Source.agg(lambda x: "|".join(sorted(set(x))))
    assert pairs.set_index(KEY).Source.sort_index().equals(expected.sort_index())
    assert pairs.SourceCount.astype(int).eq(pairs.Source.str.count(r"\|")+1).all()
    if mode != "baseline":
        assert links.loc[links.Source.eq("ChEMBL"), "MOA_GENE"].eq(links.loc[links.Source.eq("ChEMBL"), "Genes"]).all()
        assert links.loc[links.Source.eq("OpenTargets"), "ot_indications"].ne("").any()
        assert links.loc[links.Source.eq("DB"), "UniProt Accessions"].ne("").any()
        assert links.loc[links.Source.eq("TTD"), "Disease"].ne("").any()
        baseline = ROOT / "outputs/baseline/pairs.csv"
        if baseline.exists():
            prior = changes.loc[changes.Change != "added", KEY].drop_duplicates()
            assert set(map(tuple, prior.values)) == set(map(tuple, read(baseline.parent, baseline.name)[KEY].values))
    print(mode, "pairs", len(pairs), "genes", pairs.Genes.nunique(), "IDs", pairs.MolecularID.nunique())
    print("Multi-source pairs", (pairs.SourceCount.astype(int)>1).sum())
    if mode == "sqlite" and (ROOT / "outputs/api/pairs.csv").exists():
        api = read(ROOT / "outputs/api", "pairs.csv")
        diff = api.merge(pairs, on=KEY+["Source"], how="outer", indicator=True)
        diff = diff[diff._merge.ne("both")]
        diff.to_csv(folder / "api_vs_sqlite.csv", index=False)
        print("API-only or SQLite-only rows", len(diff))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["baseline", "api", "sqlite"])
    validate(parser.parse_args().mode)
