# Replay the heart ATAC summary

[Rebuild script](../scripts/rebuild_heart_atac.py) | [Oxford downloads](https://datashare.molbiol.ox.ac.uk/public/project/rileylab/aalizada/epicardial-synteny-browser/peak-exports.html#mouseOriginConservationDownloads) | [Snapshot hashes and counts](data/atac_heart.md) | [Reference TSV](data/atac_heart.tsv)

This re-tabulates four **published draft conservation decisions**: human
origin (8 December 2026) and mouse origin (13 December 2026), each with a
same-type and an all-types comparison. It does not call peaks, align genomes,
repeat the reciprocal chain test, or validate those decisions against raw data.
The current `heart-orthomap atac` algorithm is not part of this replay.

## Commands

Use Python 3.10+ from the repository root. The replay and its tests use
only the standard library. These two commands require no network access:

```bash
python scripts/rebuild_heart_atac.py --list-sources
python -m unittest discover -s tests -p test_rebuild_heart_atac.py -v
```

Choose **one** replay mode. For offline use, place the four original
`.tsv.gz` files in one directory using the basenames from `--list-sources`.
Do not decompress or recompress them.

```bash
python scripts/rebuild_heart_atac.py --input-dir catalogues --out replay.tsv
```

Alternatively, explicitly stream the four Oxford URLs in sequence
(about **1.41 GB** transferred; no download cache or resume):

```bash
python scripts/rebuild_heart_atac.py --download --out replay.tsv
```

Use a fresh filename in an existing directory. The script hashes compressed
bytes as it parses the gzip streams, retaining counts rather than per-peak
records. It checks the two exact headers, row widths, hg38/mm10 direction,
scope, six source groups, decision mapping, four class totals per file and
equal per-type denominators across scopes. A changed archive, including a
recompressed copy, fails even if its counts match. There is no unpinned mode.

The output is created only after all inputs and the generated TSV match
their SHA-256 pins. Expect 96 data rows, UTF-8 with LF endings, and SHA-256
`bd1bd3f948996dead6a08c99bb0f3f24132415287e76ff8a01ba9d566bd8188c`.
To compare with the checked-out file and optionally plot using the
[plots extra](ATAC.md):

```bash
python -c "from pathlib import Path; import sys; sys.exit(Path('replay.tsv').read_bytes() != Path('docs/data/atac_heart.tsv').read_bytes())"
heart-orthomap plot-atac --summary replay.tsv --out replay-figures
```

## What is counted

Each row is a source interval **membership** in a coarse cell type. Use
`Conservation` for the current scope, not the auxiliary same-type column.
`Conserved` contributes to breadth 2. Split source-specific calls by
`Evidence`: aligned without qualifying target accessibility is 1; a covered
contig but unaligned peak is `no_alignment`. Missing contig alignment and
undetermined calls are `unresolved`. All four classes, including zeros, enter
the table; fractions use the full source-type denominator.

Each scope has 6,395,283 human or 2,712,009 mouse memberships. Do not add
scopes, directions or overlapping cell types to infer unique loci. The
offline tests use synthetic gzip streams and check release pins and totals;
they do not establish that the remote archives still match the snapshots.
