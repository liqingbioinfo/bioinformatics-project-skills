# Proximity-based variant → gene links

**Purpose.** List the genes near each lead variant as *positional candidates*, with distances, so that later evidence (colocalization, SMR, MR, functional data) can be attached to a defined candidate set.

> **Evidence label: proximity.** Being near a variant does not show that a gene is regulated by it. The nearest gene is frequently not the causal gene, and the window size is a convention. Every output row therefore carries `evidence_type = proximity`.

## `proximity_genes.R` (config-driven)

**Provenance:** written by Qing Li (2026-12) from her earlier `get_cisgene_annotation()` and `get_gene_annotation()` functions. One intentional change: the earlier functions kept a gene only when its start or end fell inside the window, so a long gene spanning the whole window was missed. Here any overlap counts.

**Steps**
1. Read the variant table and normalize chromosome names (the `chr` prefix is optional).
2. Read `gene` records from the GTF and keep the configured `gene_type`s.
3. Find every gene body overlapping `[pos − flank, pos + flank]`.
4. Compute the distance to the gene body (0 = variant inside the gene) and to the strand-aware TSS, then rank genes per variant.
5. Report variants with no gene in the window. Don't drop them silently.

**Inputs and config:** [`config/proximity_genes.example.yaml`](config/proximity_genes.example.yaml)
- variant table with ID, chromosome and position columns (names set in the config)
- GENCODE GTF (`.gtf` or `.gtf.gz`) on the **same build** as the variants
- `flank_bp`: 500 kb in the example, the flank used around lead variants in the original coloc work
- gene-type filter

```bash
Rscript proximity_genes.R --config config/proximity_genes.example.yaml
```

**Output:** one TSV row per variant–gene pair with the columns `variant_id, chrom, pos, gene_id, gene_name, gene_type, strand, start, end, tss, distance_to_gene_body, distance_to_tss, variant_in_gene_body, rank_by_gene_body_distance, evidence_type`.

**Dependencies:** R with `yaml` and `data.table`, and `zcat`/`grep` on the PATH.

**Validation:** [`tests/make_synthetic_inputs.sh`](tests/make_synthetic_inputs.sh) builds a four-gene synthetic GTF. Running the script on it returns the expected three genes, including the long gene that spans the window, and the expected distances. It reports the variant with no nearby gene and excludes the lncRNA through the type filter. It has not yet been run on a real locus list.

```bash
bash tests/make_synthetic_inputs.sh /tmp/prox_test
Rscript proximity_genes.R --config /tmp/prox_test/test_config.yaml
```

## `ProximalDistal.sh` (study-specific, co-developed)

This script intersects variants with enhancer–promoter resources: FANTOM5 enhancers, super-enhancers, EnhancerAtlas, 4DGenome, and published CRC or breast Hi-C/HiChIP sets cited by PMID. It's a *distal* (chromatin-contact) complement to proximity.

- Co-developed with a Guo lab member; the reference paths are that colleague's.
- It uses CrossMap to lift hg38 → hg19 first, because those resources are hg19.
- It isn't parameterized. Treat it as a record of the method.
- Overlapping a variant with an enhancer that contacts a promoter supports a hypothesis. It doesn't establish regulation of that gene in the relevant cell type.
