# Cross-species RNA panels

Prepare raw counts for downstream integration from **two or more species**.
Use scRNA-seq or the RNA assay of a multiome experiment. This preparation step
does not integrate or impute counts. Continue with [Seurat CCA2](REPRODUCE.md).

## Offline smoke test

From this checkout with Python 3.10+ and the project dependencies installed:

```sh
PYTHONPATH=src python examples/rna_demo.py --out demo
PYTHONPATH=src python -m unittest discover -s tests -p test_rna_panel.py
```

Use a new output directory. The seeded demo makes 300 cells per species and
five shared labels. The outputs are `demo/panel3/combined_counts.h5ad`
(900 cells x 544 variable genes) and `demo/panel5/combined_counts.h5ad`
(1,500 x 512). The fifth assay lacks 32 mapped genes. These are synthetic
inputs for testing downstream workflows, not biological evidence.

## Inputs

Write one tab-separated manifest per panel, one row per species. Paths in the
manifest are relative to its directory. Example:

```tsv
species	counts_h5ad	reference_species	cell_type	mapping	counts_layer
human	human.h5ad	human	annotation	identity	counts
mouse	mouse.h5ad	human	cell_type	bundled	X
zebrafish	fish.h5ad	human	class	bundled	counts
other	other.h5ad	human	annotation	other_to_human.tsv	counts
```

```sh
PYTHONPATH=src python scripts/rna_panel.py --manifest panel.tsv --out results --min-cells 20
```

- Supply the **full native RNA axis** before feature selection. Use unique
  `var_names` matching map IDs exactly and unique native `obs_names` within
  each species. `counts_layer` defaults to `counts` if the column is omitted;
  `X` explicitly selects raw X. Use finite nonnegative integer counts and
  positive native libraries. Declared mixed modalities are rejected by
  `require_rna_features`; without modality annotations check RNA purity yourself.
- Name the same included reference on every row. Only its mapping is
  `identity`. For other species supply a TSV with `source_gene` and
  `reference_gene` columns, neither repeated nor empty. Resolve ambiguous
  orthology upstream on the full graph, not just genes observed here.
  Alternatively `bundled` uses degree-one edges in both directions for
  mouse or zebrafish to human (unversioned Ensembl gene IDs).
- `cell_type` names an **obs column**, not a constant label. Without a
  crosswalk, exact strings must already mean the same thing across species.
  To harmonize labels, add `--label-crosswalk labels.tsv` with columns
  `species`, `source_cell_type`, `cell_type`. Provide exactly one mapping
  for each observed species/label pair, including unchanged labels. Many
  source labels can share one target. Review lineage, stage and marker evidence
  first; keep uncertain subtypes distinct or use a defensible coarser class.
  Never force matches to obtain complete panels.

## Integration handoff

Use **`results/combined_counts.h5ad`**. Sparse `X` and `layers["counts"]`
hold identical integer counts, cells by genes. For Seurat use one copy,
transposed to genes by cells if importing manually. Keep the combined cell
names aligned with metadata; barcodes alone may repeat across species.

- `obs` retains native annotations including `integration_batch` when present.
  Canonical fields are `species`, `cell_type`, `barcode` (original obs name)
  and `native_library_size` (total RNA counts **before** mapping). Conflicting
  input fields are backed up with a `native_` prefix. Cell names are
  `<URL-escaped species>:<barcode>`. Metadata missing in some species stays missing.
- Each run intersects measured, mapped features in reference input order.
  An assayed all-zero gene is retained; an unmeasured gene is never padded
  with zeros. `var` records each species' source IDs and native annotations
  for retained genes. Embeddings and graphs are not transferred.

## QC and interpretation

- `species_qc.tsv`: compare native, mapped and common gene counts, median
  library size, median per-cell retained fraction and empty restricted cells.
  Review low-retention species, barcode collisions, doublets, sample quality
  and batch/stage balance before integration. No cells are silently filtered.
- `support.tsv`: inspect target and rest cell counts for every species and
  label. Both must reach `--min-cells` (default 5) **within each species**.
  A missing label has zero supporting cells, not zero expression.
- `native_profiles.tsv.gz`: every observed type and native gene, even unmapped.
  Detection is the fraction with raw counts > 0. Expression is the mean of
  **per-cell** `log1p(10000 * count / native_library_size)`, including measured
  zeros. Both use the full native assay before restriction. Deltas subtract
  the pooled other cells of that species. Enrichment requires higher detection
  and a mean increase > 1e-12 (roundoff tolerance); insufficient support leaves
  the call blank.
- `shared_signal.tsv.gz`: common genes only. A shared call is true only when
  enriched in **every** species, false for a fully evaluable disagreement or
  lack of enrichment, and blank if any comparison is unevaluable. These
  pooled-cell summaries are descriptive, not donor-level evidence of conservation.
- `receipt.json`: run parameters, dimensions and SHA-256 of the script,
  manifest, input H5ADs, applicable map files, optional crosswalk and all
  data outputs. Hashes cover file bytes, not filenames or decompressed text.
  Keep inputs immutable during the run and review metadata before sharing.
