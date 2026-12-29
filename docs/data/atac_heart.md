# Heart Multiome: native peak sharing

[Reconstruct this table](../HEART_REPLAY.md) | [Start a new alignment run](../HEART_BEDS.md)

[Plot data](atac_heart.tsv) | [Workflow](../ATAC.md) |
[Oxford catalogue and downloads](https://datashare.molbiol.ox.ac.uk/public/project/rileylab/aalizada/epicardial-synteny-browser/peak-exports.html#mouseOriginConservationDownloads)

These are **re-tabulations of the existing draft human and mouse heart
catalogues**, not an EPO result or a new genome-wide run of this package.
The plots use only the aggregate TSV. Regenerate all eight plots in SVG
and PNG from the repository root:

```bash
heart-orthomap plot-atac --summary docs/data/atac_heart.tsv --out heart-figures
```

## Epicardium

| Source | Native peaks | Same cell type | Any tested type | Aligned, no same-type hit | No alignment | Same-type unresolved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Human | 269,086 | 130,712 (48.6%) | 133,617 (49.7%) | 67,817 | 65,625 | 4,932 |
| Mouse | 550,426 | 216,707 (39.4%) | 386,617 (70.2%) | 248,131 | 80,070 | 5,518 |

The two directions ask different questions. Multiple peaks can match
one partner. For mouse Epicardium, allowing other human types gives
169,910 additional supported records. This difference need not reflect
biological switching: annotation, coverage and sampling also matter.

## Same cell type

![Human counts and proportions](../figures/atac_human_same_stacked.svg)
![Human circles with values for small categories](../figures/atac_human_same_donuts.svg)
![Mouse counts and proportions](../figures/atac_mouse_same_stacked.svg)
![Mouse circles with values for small categories](../figures/atac_mouse_same_donuts.svg)

## Any tested target cell type

![Human counts and proportions across target groups](../figures/atac_human_any_stacked.svg)
![Human circles, any target type](../figures/atac_human_any_donuts.svg)
![Mouse counts and proportions across target groups](../figures/atac_mouse_any_stacked.svg)
![Mouse circles, any target type](../figures/atac_mouse_any_donuts.svg)

## Catalogue checks

Native human hg38 and mouse mm10 peak sets were compared via reciprocal
UCSC chain projections (minimum 20 paired bp). These are matrix-defined
intervals, not fresh fragment-based peak calls. The six coarse groups are
Epicardium, Mesenchymal, Cardiomyocytes, Endothelium, Neural and Leukocytes.
The mouse matrix screen required detection in at least three cells and
at least 1% of a stage/group of at least ten cells. Mouse groups use
transferred coarse labels, not inferred fine labels. Native mouse stages
E8.5, E10.5, E14.5, E15.5 and E16.5 are pooled; no age equivalence is assumed.

The source catalogue contains 6,388,764 distinct human and 644,202 distinct
mouse intervals. Counts below are **interval by cell-type memberships**,
not deduplicated across groups. A conservation record contributes one vote
per source type in each separate comparison. Group by source coarse type,
then count `Conserved` as 2; split the historical source-specific category
by `Evidence` into aligned without a qualifying accessible hit (1) and
`Contig covered; peak did not align` (no alignment). Keep missing contig
alignment and undetermined calls unresolved. Divide by all memberships in
that source type and scope, not only aligned records.

| Source and scope | 1 | 2 | No alignment | Unresolved | Memberships |
| --- | ---: | ---: | ---: | ---: | ---: |
| Human, same | 1,899,021 | 2,779,946 | 1,616,577 | 99,739 | 6,395,283 |
| Human, any | 1,746,098 | 2,930,104 | 1,616,577 | 102,504 | 6,395,283 |
| Mouse, same | 907,026 | 1,392,210 | 382,743 | 30,030 | 2,712,009 |
| Mouse, any | 351,159 | 1,942,228 | 382,743 | 35,879 | 2,712,009 |

Source snapshots (SHA-256 of compressed bytes, human 8 December, mouse
13 December 2026):

```text
8834e39befc9940f9e3ba3ef8b99343b21091adf17e6f2e0a32e2e22fb989647  human_mouse_peak_conservation_same_cell_type_draft_20261208.tsv.gz
c4db4b7e0875f19bee627101bd8848829b65186214d11011f46b1a183a40fdae  human_mouse_peak_conservation_all_cell_types_draft_20261208.tsv.gz
ef7e5b28aedc842bb10e0aae6d352552d2a36d1438dfa6a1d9c07509194e7583  mouse_human_peak_conservation_same_cell_type_draft.tsv.gz
7a874afbeb4977c8b464a37e9747513d9f1d028263b3a277db923906a3da1177  mouse_human_peak_conservation_all_cell_types_draft.tsv.gz
```
