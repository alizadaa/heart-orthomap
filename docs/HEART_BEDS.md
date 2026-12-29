# Recompute human and mouse heart overlaps

Use the [snapshot replay](HEART_REPLAY.md) to regenerate the historical plots.
For a **new** chain comparison, the script below reconstructs pooled native
BEDs from the two same-type snapshots. The coordinates, IDs and source labels
are inputs. The archived conservation outcomes are not used as predictions.

## Prepare inputs

From a checkout, use a new folder with ample storage. The first command
lists two Oxford snapshots, hg38 and mm10 chromosome sizes and aliases, and
both directional UCSC liftOver chains. Review the URLs and terms before
fetching. Keep the exact downloaded filenames and compressed bytes.

```bash
python scripts/heart_beds.py --list-sources
mkdir inputs-atac
python scripts/heart_beds.py --list-sources | while read -r algorithm sha url; do
  curl -fL --retry 2 "$url" -o "inputs-atac/${url##*/}" || exit 1
done
python scripts/heart_beds.py --input-dir inputs-atac --out native-beds
```

All eight files must pass SHA-256. Use the same `inputs-atac` directory for
the snapshot replay after adding the two other scope files. The generated
`receipt.json` documents contig translations and counts. Exact aliases only:
e.g. GL000008.2 maps via the matching hg38 chromAlias file, not by adding
a chr prefix. Unknown or ambiguous aliases, out-of-bounds coordinates,
wrong assemblies, missing groups and count changes stop the run rather
than dropping rows. No build conversion is implied by renaming a contig.

Expected: 12 BED4s (six cell types per species), 6,395,283 human and
2,712,009 mouse memberships. Archived distinct intervals: 6,388,764 and
644,202 respectively. Check distinct native intervals after alias resolution
against `master.tsv.gz`, and inspect unexpected duplicate collapses. No
individual sample, donor, fragment or stage reconstruction is possible here.

## Run the plan on a high-memory machine

```bash
heart-orthomap atac --config native-beds/plan.json --out recomputed
heart-orthomap plot-atac --summary recomputed/summary.tsv --out recomputed-plots
```

The reference implementation holds large interval and alignment indexes in
RAM. Measure a smaller pilot before a cluster run; do not treat a partial
output as a full result. The [ATAC guide](ATAC.md) defines the 20 paired bp
test and both scopes. Check report.json and the per-group totals before
comparing your summary to the [archived counts](data/atac_heart.md).
This is a new algorithm run, not a promise of identical historical pair counts:
the current reverse-tie rules, alias normalization and tested-contig policy
can change outcomes. The historical aggregate does not determine the total
number of individual partner pairs.
