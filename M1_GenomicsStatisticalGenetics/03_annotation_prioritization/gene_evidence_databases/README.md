# Gene-level evidence databases

**Purpose.** Add gene-level context to candidate genes after variant-to-gene linking. This step doesn't prioritize genes on its own.

| File | What it is | Status |
| --- | --- | --- |
| [`FunctionalBasic.R`](FunctionalBasic.R) | `get_depmap_ceres_scores()` returns DepMap CRISPR (Chronos) gene-effect scores for the cell lines of one disease. `get_reported_genes()` joins a curated list of previously reported genes. Three functions are empty stubs | Qing Li. Hard-coded reference directory (`w_k`) |
| [`FunctionalQuery.R`](FunctionalQuery.R) | Example calls of the functions above for manuscript gene lists | Qing Li. Study-specific paths. Not a reusable workflow |
| `Functional Databases.xlsx` | One-sheet list of functional-annotation resources (starts with Roadmap annotations) | Reference notes |

**Caveats**
- A DepMap gene effect is measured in cancer cell lines. A strong dependency supports biological relevance in that model, not a germline-risk mechanism.
- "Previously reported" lists are biased toward well-studied genes. Use them for context, not as a filter.
- Record the DepMap release with any result, because scores change between releases.
