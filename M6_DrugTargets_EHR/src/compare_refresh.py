"""Compare all exported evidence fields independently of ordering and summarize pair changes."""
from collections import Counter
import csv
from drug_links import ROOT, KEY, SOURCES
from validate import read

OUT = ROOT / "outputs"


def evidence(mode, source):
    with (OUT / mode / "evidence.csv").open(encoding="utf8", newline="") as stream:
        rows = csv.reader(stream)
        header = next(rows)
        index = header.index("Source")
        return header, Counter(tuple(row) for row in rows if row[index] == source)


def main():
    sql = read(OUT / "sqlite", "pairs.csv")
    api = read(OUT / "api", "pairs.csv")
    baseline = read(OUT / "baseline", "pairs.csv")
    pair_diff = sql.merge(api, how="outer", indicator=True)
    assert (pair_diff._merge == "both").all(), "SQL/API pair mismatch"
    sources = read(OUT / "sqlite", "source_changes.csv")
    lines = ["# Four-source refresh", "",
             "The baseline is the normalized March 2025 workbook. Counts use gene symbol and molecular ID. Different IDs can represent the same drug.", "",
             "| Source | Baseline | Added | Removed | Retained | Current | SQL-only evidence rows | API-only evidence rows |",
             "|---|---:|---:|---:|---:|---:|---:|---:|"]
    mismatches = 0
    for source in SOURCES:
        head, a = evidence("sqlite", source)
        other, b = evidence("api", source)
        assert head == other, "Evidence headers differ"
        left, right = sum((a-b).values()), sum((b-a).values())
        mismatches += left + right
        counts = sources[sources.Source == source].Change.value_counts()
        add, remove, keep = [counts.get(k, 0) for k in ("added", "removed", "retained")]
        lines.append(f"| {source} | {remove+keep:,} | {add:,} | {remove:,} | {keep:,} | {add+keep:,} | {left:,} | {right:,} |")
    changes = baseline[KEY].merge(sql[KEY], on=KEY, how="outer", indicator=True)
    changes["Change"] = changes.pop("_merge").map({"left_only":"removed", "right_only":"added", "both":"retained"})
    changes.to_csv(OUT / "combined_changes.csv", index=False)
    totals = changes.Change.value_counts()
    lines += [f"| Combined | {len(baseline):,} | {totals['added']:,} | {totals['removed']:,} | {totals['retained']:,} | {len(sql):,} | | |", "",
              f"SQL and API agree on {len(sql):,} pairs including source membership. Across all evidence fields, {mismatches:,} rows differ after ignoring row order.", "",
              "ChEMBL 37 includes phase 1 or higher human target mechanisms. Family and complex members are included. DrugBank uses the supplied XML exported on 2025-01-02, version 5.1. TTD uses 10.1.01. Open Targets 26.12 combines clinical and mechanism links.", "",
              "Added and removed records reflect source and processing changes. TTD includes nonhuman targets. Overlapping sources are counted once in the combined row."]
    (OUT / "refresh_summary.md").write_text("\n".join(lines)+"\n",encoding="utf8")
    print("\n".join(lines))
    if mismatches:
        raise ValueError("Check evidence differences")


if __name__ == "__main__":
    main()
