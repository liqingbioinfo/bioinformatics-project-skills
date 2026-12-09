#!/usr/bin/env python3
"""Combine per-chromosome REGENIE step-2 results for one trait and report basic GWAS QC.

Usage:
    python3 summarize_regenie.py --out PREFIX chr1_TRAIT.regenie.gz chr2_TRAIT.regenie.gz ...

Writes:
    PREFIX.regenie.tsv.gz   all chromosomes, with a P column added (P = 10^-LOG10P)
    PREFIX.summary.tsv      variants, genomic-control lambda, genome-wide significant count,
                            tests flagged in EXTRA (e.g. Firth/SPA failures)
    PREFIX.top_hits.tsv     variants with P < 5e-8, most significant first

Lambda GC = chi-square(1 df) quantile at the median P divided by 0.4549364 (the median of a
chi-square with 1 df). REGENIE reports -log10 P (LOG10P) so very small P values stay exact.
Only the Python standard library is used. Provenance: Qing (Leah) Li, 2026-12.
"""
import argparse
import gzip
import statistics
import sys
from statistics import NormalDist

GWS_LOG10P = 7.301029995663981  # -log10(5e-8)


def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("files", nargs="+")
    a = ap.parse_args()

    header, rows, missing = None, [], []
    for f in a.files:
        try:
            fh = open_any(f)
        except FileNotFoundError:
            missing.append(f)
            continue
        with fh:
            h = fh.readline().split()
            if header is None:
                header = h
            elif h != header:
                sys.exit(f"Header differs in {f}")
            rows.extend(line.split() for line in fh if line.strip())
    if header is None:
        sys.exit("No REGENIE result files found")
    if missing:
        print(f"WARNING: {len(missing)} file(s) missing, e.g. {missing[0]}", file=sys.stderr)

    i_log = header.index("LOG10P")
    i_extra = header.index("EXTRA") if "EXTRA" in header else None
    logp = []
    for r in rows:
        try:
            logp.append(float(r[i_log]))
        except ValueError:          # "NA" when the test failed
            logp.append(None)
    ok = [x for x in logp if x is not None]

    with gzip.open(a.out + ".regenie.tsv.gz", "wt") as out:
        out.write("\t".join(header + ["P"]) + "\n")
        for r, lp in zip(rows, logp):
            out.write("\t".join(r + ["NA" if lp is None else f"{10 ** -lp:.6g}"]) + "\n")

    if ok:
        p_median = 10 ** -statistics.median(ok)
        lam = NormalDist().inv_cdf(1 - p_median / 2) ** 2 / 0.4549364
    else:
        lam = float("nan")
    flagged = sum(1 for r in rows if i_extra is not None and r[i_extra] not in ("NA", "."))
    hits = sorted((r for r, lp in zip(rows, logp) if lp is not None and lp >= GWS_LOG10P),
                  key=lambda r: -float(r[i_log]))

    with open(a.out + ".summary.tsv", "w") as s:
        s.write("files\tfiles_missing\tvariants\tvariants_with_P\tlambda_gc\tn_P_below_5e-8\tn_EXTRA_flagged\n")
        s.write(f"{len(a.files)}\t{len(missing)}\t{len(rows)}\t{len(ok)}\t{lam:.4f}\t{len(hits)}\t{flagged}\n")
    with open(a.out + ".top_hits.tsv", "w") as t:
        t.write("\t".join(header) + "\n")
        for r in hits:
            t.write("\t".join(r) + "\n")
    print(f"{a.out}: {len(rows)} variants, lambda_GC={lam:.3f}, {len(hits)} with P<5e-8, {flagged} flagged in EXTRA")
    return 0


if __name__ == "__main__":
    sys.exit(main())
