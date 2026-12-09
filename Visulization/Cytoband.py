import pandas as pd
from intervaltree import IntervalTree
# Example: load your tables
# A has columns: genename, chr, start, end
# B has columns: chr, start, end, cytoname
A = st14_new
B = hg38_cyto

# (Optional) normalize chromosome labels (e.g., ensure both have or don’t have 'chr' prefix)
def normalize_chr(s):
    s = str(s)
    return s if s.startswith("chr") else f"chr{s}"
A["chr"] = A["chr"].map(normalize_chr)
B["chr"] = B["chr"].map(normalize_chr)

# Build interval trees for B by chromosome
trees = {}
for chrom, dfc in B.groupby("chr"):
    t = IntervalTree()
    for _, r in dfc.iterrows():
        # IntervalTree uses [begin, end); genomics often uses closed intervals.
        # Adjust if you need inclusive ends (e.g., r.end + 1).
        t.addi(int(r.start), int(r.end), r.cytoname)
    trees[chrom] = t

def best_cyto_for_gene(chrom, start, end):
    t = trees.get(chrom)
    if t is None:
        return None
    # Query overlaps
    hits = t.overlap(int(start), int(end))
    if not hits:
        return None
#     # Pick the hit with the largest overlap
#     def overlap_len(iv):
#         left = max(int(start), iv.begin)
#         right = min(int(end), iv.end)
#         return max(0, right - left)
#     best = max(hits, key=overlap_len)
    return ";".join(sorted(set([iv.data for iv in hits])))

A["cytoname"] = A.apply(lambda r: best_cyto_for_gene(r["chr"], r["start"], r["end"]), axis=1)

# Result: A now has a 'cytoname' column
A.to_csv(wk/"st14_update.csv", index=False)