# ATAC peak conservation across species

The unit of analysis is a **native source peak in a source cell type**.
We ask whether its aligned bases overlap a qualifying native target peak.
We do not project all species onto a single union interval, infer peak
orthology from gene names, or call peaks from fragments.

![Counting supported species, including the source](figures/atac_workflow.svg)

## 1. Run the example

From the repository root with Python 3.10 or newer:

```bash
python -m pip install '.[plots]'
heart-orthomap atac --config examples/atac/plan.json --out demo-peaks
heart-orthomap plot-atac --summary demo-peaks/summary.tsv --out demo-plots
```

[Input plan](../examples/atac/plan.json) | [Measured heart results](data/atac_heart.md)

For the real human and mouse inputs, see [heart BED extraction and chain plan](HEART_BEDS.md)
or [replay the archived calls](HEART_REPLAY.md). These answer different questions.

**Synthetic three-species check.** Six fictional human intervals, one forward
and one reverse-strand target genome. These are toy coordinates, not a heart
result or evidence of conservation in a third species.

![Three-species synthetic example](figures/atac_synthetic_stacked.svg)

| Source interval | Same-type result | Reason |
| --- | --- | --- |
| H:10-50 | 3 species | Mouse and third species supported |
| H:100-140 | 2 species | Two mouse partners, only one target species |
| H:210-250 | 1 species | Both targets align; neither has a qualifying peak |
| H:310-350 | 1 species | Only mouse Mesenchymal matches; becomes 2 under `any` |
| H:480-490 | Unresolved | Shorter than the required 20 bp |
| H:700-740 | No alignment | Outside the aligned part of a represented contig |

## 2. Define the samples

Use native, QC-passed accessible intervals. Document your assay, donor support,
blacklist, depth, peak calling or detection threshold and cell-type crosswalk
before looking at sharing. A differential peak set answers a different question
from an accessibility catalogue. Do not combine them as replicate calls.

Start with one pair. Save this JSON beside the input files:

```json
{
  "method": "chain",
  "min_bp": 20,
  "species": {
    "human": {
      "assembly": "hg38", "sizes": "hg38.chrom.sizes",
      "samples": [
        {"id":"h_epi", "cell_type":"Epicardium", "stage":"pooled", "bed":"human_epi.bed.gz"}
      ]
    },
    "mouse": {
      "assembly": "mm10", "sizes": "mm10.chrom.sizes",
      "samples": [
        {"id":"m_epi", "cell_type":"Epicardium", "stage":"E14.5", "bed":"mouse_epi.bed.gz"}
      ]
    }
  },
  "maps": [
    {"source":"human", "target":"mouse", "forward":"hg38ToMm10.over.chain.gz",
     "reverse":"mm10ToHg38.over.chain.gz"}
  ]
}
```

- Paths are relative to the plan. Species keys begin with a lower-case letter;
  subsequent characters may be lower-case letters, digits, underscores, dots or hyphens.
- Supply two-column chromosome sizes (name and length) for the exact build,
  including chain contigs. Check aliases first: `1` and `chr1` are different.
  Coordinates must fit their contig. Assembly labels are metadata, not proof of build.
- Use a separate nonempty tab-delimited BED per sample or stratum. Start is
  zero-based and end exclusive; extra columns are preserved, not interpreted.
  Use one unique `id` per species and sample. Match `cell_type` strings exactly.
  For higher resolution, create a separate plan with harmonized finer labels.
- By default, contigs with calls represent the sample's tested contigs.
  Specify `"contigs":["chr1","chr2"]` only when you know those contigs were
  assayed, even if one lacks peaks. Missing samples are not empty BEDs.
- The master retains each distinct native chromosome/start/end once per
  species. Overlapping but different intervals remain distinct. Membership
  across samples in the same type is pooled by union; the sample and stage
  remain traceable in `calls`. To compare developmental windows, **run one
  plan per predeclared stage pairing**. Stage names do not establish equivalence.

## 3. Choose one alignment analysis

**Reciprocal chain analysis.** Supply two independently generated directional
[UCSC liftOver chains](https://genome.ucsc.edu/goldenPath/help/chain.html).
The chain target (t) is the input assembly, query (q) the destination.
For example, use the [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/)
and [mm10](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/) directories.
Do not invert the forward chain and call it independent evidence.
This implementation reads chain blocks directly; it is not the liftOver binary
and does not use its default minMatch setting.

1. Clip ungapped blocks to the native peak. Rank chains by mapped source bases,
   breaking ties by chain score. Equally ranked distinct placements are ambiguous.
2. Collect candidate native partners that intersect a mapped block in either
   direction. Do not count the gap between blocks as aligned.
3. For each peak pair, count forward and reverse overlap and the union of bases
   whose base-to-base mappings agree in both directions (including relative
   strand and offset). Require at least `min_bp` reciprocal bp in that **pair**,
   default 20. Two overlapping spans alone do not suffice. This is coordinate
   agreement, not necessarily nucleotide identity.
4. A valid partner is sufficient. Without one, an overlap reaching the cutoff
   in only one direction or failing exact reciprocity is unresolved. If a
   tied reverse placement could reach the threshold, the status is
   `ambiguous_reverse`. No tied placement is counted as a match. In
   `pairs.tsv.gz`, `ambiguous_reverse_bp` is the largest overlap for any
   single tied reverse chain, never a sum over alternative placements.

**EPO analysis.** Follow the [offline EPO recipe](epo_input.md). This is a
separate one-way test of shared accessibility at aligned bases. Default: at
least one paired bp in a native target peak. Do not pool these calls with
the chain analysis. For sensitivity, rerun in separate folders with 20, 50 or
100 bp per partner. Verify the target assembly; a GRCm39 alignment does not
match mm10 peaks. Not every alignment set spans every species.

**Upgrading from 0.3.0:** rerun chain comparisons before interpreting
source-only peaks. A reverse-only candidate could previously disappear
when two distinct reverse placements tied. Use a fresh output directory.
The historical heart catalogue plots are not reanalyses by this package.

## 4. Scale to multiple species

Add assemblies and samples under `species`. Add one chain pair per unordered
species pair or one EPO entry per requested direction. Omit `origins` to score
every origin; set `"origins":["human"]` for just human-anchored comparisons.
Only direct source-to-target alignments count. A mouse hit and a third-species
hit to human do not establish a mouse-to-third-species match or a three-way
alignment of exactly the same nucleotides.

Run a separate two-species plan before adding a third or fifth species.
Unassessed targets keep their unresolved status in the larger panel. Existing
pair evidence is preserved. If assemblies or methods differ, compare separate
runs, never mix coordinates. Large catalogs are held in memory; measure a
pilot on cluster storage before a full run. Do not split by chromosome in
a way that removes translocated targets or alternative chain placements.

## 5. Inspect and plot

```bash
heart-orthomap atac --config study.json --out study-peaks
heart-orthomap plot-atac --summary study-peaks/summary.tsv --out study-plots
```

Both commands require fresh output directories. A successful analysis ends
with `report.json` (plan, version, cutoff, native totals, input and output
SHA-256 hashes). Do not use partial outputs. Plots are exported as SVG and PNG.

| Output | What it contains |
| --- | --- |
| `master.tsv.gz` | One row per native interval, assembly, cell types, sample IDs and stages |
| `calls.tsv.gz` | Input line membership including duplicates and extra BED fields |
| `blocks.tsv.gz` | Selected ungapped projections in both genomes' forward coordinates with relative strand |
| `pairs.tsv.gz` | Candidate partner IDs, bp evidence, pass flag and target sample IDs; reverse and reciprocal bp blank for EPO |
| `evidence.tsv.gz` | One decision per source interval, type, scope and target species, with mapping and passing partner IDs |
| `breadth.tsv.gz` | Source peak and type, comparison scope, tested panel, classification, supported species and lower bound |
| `summary.tsv` | Chart data: count, denominator and fraction, including explicit zero categories |

Use `peak_id` to join the source records. Resolve `partner_id` against the
target's `master` and `calls` rows. Parse list fields as JSON after reading
the tab-delimited records with CSV quoting. For example, export the aligned
source-only Epicardium master intervals:

```python
import pandas as pd

def read(name):
    return pd.read_csv(f"study-peaks/{name}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)

master, breadth = read("master"), read("breadth")
subset = breadth.query("scope == 'same' and cell_type == 'Epicardium' and breadth == '1'")
hits = subset.merge(master, on="peak_id", validate="many_to_one")
hits.loc[hits.species == "human", ["chrom","start","end","peak_id"]].to_csv(
    "human_epi_aligned_only.bed", sep="\t", index=False, header=False)
```

## 6. Interpret the denominator

`same` requires the source cell type in the target. `any` allows support
from any tested target group. They are separate comparisons, not additive.

- **1 species** means every target has a usable aligned interval but no
  qualifying hit in scope. A group needs coverage of the target contig
  in at least one sample. For a negative `any` call this applies to all
  tested groups. It is an operational source-only call, not proof of loss.
- **2, 3, ... species** count the source plus each supported target once.
  Multiple peaks or stages in a target never inflate breadth.
- **No alignment** means a represented contig or queried window had no
  paired bases at the peak in at least one target. It is not a negative.
- **Unresolved** takes precedence for missing maps, queries, cell types or
  contig coverage, ambiguous placement, short alignment or failed reciprocity.
  The lower bound still records any positive targets.

All records in that source cell type enter the fraction denominator,
including no alignment and unresolved. Verify counts sum to the group
total. Never add the two scopes, both origins, or overlapping group totals
as distinct loci. Differences in depth, peak width, stage and annotation can
change apparent sharing. This analysis alone establishes neither conserved
motif function nor conserved GRN edges.
