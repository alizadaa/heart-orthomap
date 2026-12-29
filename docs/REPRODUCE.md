# Reproduce a comparison

| Goal | Start here | Verification |
| --- | --- | --- |
| Fit three and five species from RNA count matrices | [RNA panels](RNA_PANEL.md), then CCA2 below | Native barcodes, counts, features, 30D embedding, graph |
| Compare expression within a cell type | [Native profiles and shared signals](RNA_PANEL.md#qc-and-interpretation) | Inspect the reference gene, source genes, rest group, support and missing values |
| Reproduce the original human/mouse heart ATAC figure data | [Snapshot replay](HEART_REPLAY.md) | Match all 96 rows byte for byte |
| Recompute overlaps from native peaks | [General BED workflow](ATAC.md) or [heart BED preparation](HEART_BEDS.md) | Inspect master, pairs, evidence and breadth |
| Use EPO instead of chain projections | [EPO guide](epo_input.md) | Rebuild runs from pinned JSON and matched assemblies |

## 1. Install a source checkout

Use a fresh environment and record the commit. Run from the checkout root;
the extra analysis scripts are not installed console commands.

```bash
git clone https://github.com/alizadaa/heart-orthomap.git
cd heart-orthomap
git rev-parse HEAD
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[plots,graph,cds]'
python -m unittest discover -s tests
python scripts/panel_maps.py
```

CCA2 also needs Rscript and Seurat 5. For example in R use
`install.packages("Seurat", repos="https://cloud.r-project.org")`.
For an ATAC-only run use `.[plots]` and skip R and the graph extras.
The full RNA example was tested with Python 3.10, NumPy 2.2.6, SciPy 1.15.2,
pandas 2.3.3, AnnData 0.11.4, Scanpy 1.11.5, igraph 1.0.0, R 4.4.3, Matrix
1.7-5, Seurat and SeuratObject 5.4.0. Archive `python -m pip freeze` and
the generated R session information. Expect small platform and version
differences in numerical results; don't use exact UMAP coordinates as a test.

## 2. Check the entire integration

```bash
python scripts/check_integration.py --out smoke --graph
```

The fixture is deliberately synthetic, not patient data. It creates all native
count matrices, mapping tables and manifests. It tests different feature order,
unmeasured genes, cells reusing barcode strings across species, native library
sizes, count layers, shared enrichment support, CCA2, UMAP and five Leiden
resolutions. It rereads the saved objects and compares them to the original
inputs. Omit `--graph` to stop after the integrated latent space.

| Output | Cells | Measured shared genes | Selected | CCA dimensions |
| --- | ---: | ---: | ---: | ---: |
| smoke/cca3/integrated.h5ad | 900 | 544 | 300 | 30 |
| smoke/cca5/integrated.h5ad | 1,500 | 512 | 300 | 30 |

## 3. Replace the synthetic data

Download each study's native counts and metadata under its access terms.
The [atlas study inventory](https://datashare.molbiol.ox.ac.uk/public/project/rileylab/aalizada/five-species-heart-atlas/#datasets)
is a starting point, **not** a list of cells retained in every fit. Check
library identities, overlapping studies, donor and stage, genotype, assay,
doublets and per-library QC before pooling. Preserve pre-filter counts and
keep a versioned inclusion table. Do not assume stages or labels correspond
by name. For multiome, extract only RNA before computing library size.
Do not feed an HVG-only matrix, integrated values or the ATAC assay to RNA mapping.

Prepare one native H5AD per species with unique cell IDs (keep original
barcodes as metadata), unversioned Ensembl IDs and a string
`obs.integration_batch` identifying species and source, e.g. `mouse|study1`.
Use a new TSV beside the data. The example assumes paths relative to a
manifest at the checkout root, not the package installation directory:

```tsv
species	counts_h5ad	reference_species	cell_type	mapping	counts_layer
human	inputs/human.h5ad	human	label	identity	counts
mouse	inputs/mouse.h5ad	human	label	bundled	counts
zebrafish	inputs/zebrafish.h5ad	human	label	bundled	counts
chicken	inputs/chicken.h5ad	human	label	examples/maps/chicken.tsv.gz	counts
rat	inputs/rat.h5ad	human	label	examples/maps/rat.tsv.gz	counts
```

Save the header and first three species as `trio.tsv` and all rows as
`five.tsv`. Use a [crosswalk](RNA_PANEL.md) if labels differ. Run each
independently so an absent species never restricts the feature set.

```bash
python scripts/rna_panel.py --manifest trio.tsv --min-cells 20 --out trio
python scripts/rna_panel.py --manifest five.tsv --min-cells 20 --out five
```

Inspect `species_qc.tsv`, `support.tsv` and `receipt.json` for each run.
Read `native_profiles.tsv.gz` before interpreting `shared_signal.tsv.gz`.
A positive shared call describes direction relative to each species' rest,
not a significance test. Composition, dropout and donor skew can confound it.
Repeat per donor and predeclared stage window before drawing biological conclusions.
Do not use the integrated coordinates to infer gene expression.

**ID checks:** Full graph reciprocal degrees precede assay restriction. Frozen
human-anchor ceilings are 17,140 mouse, 10,207 zebrafish, 12,867 chicken and
16,449 rat pairs. The intersections before measurement are 9,803 for the trio
and 8,057 for all five. The older unvalidated Ensembl field for zebrafish
ASS1 contained a ZFIN identifier, not an Ensembl gene ID; it is quarantined.
The older graph-key count is not a measured feature count. Strict mapping
also excludes genes with paralogs such as zebrafish WT1; review their
native profiles rather than inferring expression loss.

The two-species `convert` CLI still targets mouse/fish to human; use the
panel script for chicken, rat or additional ID maps. The checkout includes
the exact compact mouse/fish graphs and the derived chicken/rat TSVs. Verify
them with `scripts/panel_maps.py`. The optional builders require original
source snapshots (hashes in the [manifest](../src/heart_orthomap/data/manifest.json)
and [builder](../scripts/panel_maps.py)); current live databases are not
replacements for the archived curated input tables. These originals are
not distributed here. No rebuilding is required to use the frozen maps.

## 4. Fit each panel after review

```bash
python scripts/integrate_panel.py trio/combined_counts.h5ad --graph --out trio-cca
python scripts/integrate_panel.py five/combined_counts.h5ad --graph --out five-cca
```

The workflow requires 50 cells per species-specific batch. It ranks genes
by within-bin standardized log variance/mean on **linear** native CP10K,
20 equal-width bins of log1p mean, stable ID tie-break, then retains
3,000 genes in input order. Use `--hvg` explicitly for smaller datasets.
The R step supplies raw layers and log1p CP10K using full native denominators,
checks layer contents before and after integration, scales and runs PCA,
then Seurat CCAIntegration with dimensions 1-30, k.filter NA, k.weight
min(60, smallest batch minus one) and seed 1234. Labels are not fit features.
With `--graph`, Scanpy uses 30 neighbors, UMAP and undirected igraph Leiden
at 0.2, 0.4, 0.8, 1.2 and 2.0. Budget memory for all inputs and dense scaled
features. Use a new directory; a missing `complete.json` means the fit is incomplete.

```python
import anndata as ad
a = ad.read_h5ad("five-cca/integrated.h5ad")
print(a, a.obs.groupby("species", observed=True).size())
print(a.obsm["X_cca2"].shape, a.var.cca2_hvg.sum())
```

X and layers/counts are mapped raw counts, **not** corrected expression or
the full native assays. Keep native H5ADs for unmapped genes and ATAC.
Cell metadata can be identifying; review before sharing.

## Replication boundary

The synthetic test verifies the pipeline, not the original atlas conclusions.
An exact historical rerun additionally requires the approved native matrices,
QC and label snapshots, ordered cell and feature axes, stage and donor
inclusion rules, and frozen benchmark evaluation cells. This checkout does
not redistribute them or reproduce all scVI, scANVI, SAMap or scIB scores.
For a fair comparison freeze those axes first and evaluate latent spaces,
not UMAPs. The historical ATAC catalogue replay is likewise distinct from a
fresh alignment or evidence for conservation of a regulatory interaction.
