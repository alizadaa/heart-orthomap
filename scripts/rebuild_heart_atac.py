#!/usr/bin/env python3
"""Re-tabulate four frozen Oxford heart catalogues, not raw peaks or alignments."""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import http.client
import io
from pathlib import Path
import sys
from typing import NamedTuple
from urllib.request import urlopen
import zlib


BASE = ("https://datashare.molbiol.ox.ac.uk/public/project/rileylab/aalizada/"
        "epicardial-synteny-browser/data/")
SUMMARY_SHA256 = "bd1bd3f948996dead6a08c99bb0f3f24132415287e76ff8a01ba9d566bd8188c"
CELLS = ("Cardiomyocytes", "Endothelium", "Epicardium", "Leukocytes", "Mesenchymal", "Neural")
BREADTH = ("1", "2", "no_alignment", "unresolved")


class Catalogue(NamedTuple):
    source: str
    scope: str
    path: str
    sha256: str
    totals: tuple[int, int, int, int]  # In BREADTH order, across all six groups.

    @property
    def target(self):
        return "mouse" if self.source == "human" else "human"

    @property
    def filename(self):
        return Path(self.path).name


# Compressed-byte pins and independent count checks from docs/data/atac_heart.md.
CATALOGUES = (
    Catalogue("human", "same", "human_mouse_peak_conservation_same_cell_type_draft_20261208.tsv.gz",
              "8834e39befc9940f9e3ba3ef8b99343b21091adf17e6f2e0a32e2e22fb989647",
              (1899021, 2779946, 1616577, 99739)),
    Catalogue("human", "any", "human_mouse_peak_conservation_all_cell_types_draft_20261208.tsv.gz",
              "c4db4b7e0875f19bee627101bd8848829b65186214d11011f46b1a183a40fdae",
              (1746098, 2930104, 1616577, 102504)),
    Catalogue("mouse", "same",
              "mouse_origin_catalogue_20261213/mouse_human_peak_conservation_same_cell_type_draft.tsv.gz",
              "ef7e5b28aedc842bb10e0aae6d352552d2a36d1438dfa6a1d9c07509194e7583",
              (907026, 1392210, 382743, 30030)),
    Catalogue("mouse", "any",
              "mouse_origin_catalogue_20261213/mouse_human_peak_conservation_all_cell_types_draft.tsv.gz",
              "7a874afbeb4977c8b464a37e9747513d9f1d028263b3a277db923906a3da1177",
              (351159, 1942228, 382743, 35879)),
)

POSITION = ["Peak ID", "Chromosome", "Start (0-based)", "End (exclusive)"]
DECISION = ["Conservation", "Evidence", "Same-cell-type result"]
HEADERS = {
    "human": POSITION + [
        "Human assembly", "Mouse assembly", "Human coarse cell type", "Human fine cell types",
    ] + DECISION + [
        "Mouse cell types with conservation", "Mouse stages with conservation", "Comparison scope",
    ],
    "mouse": POSITION + [
        "Mouse assembly", "Human assembly", "Mouse coarse cell type", "Mouse fine cell types",
        "Mouse source stages", "Mouse source datasets", "Source evidence",
    ] + DECISION + [
        "Human cell types with conservation", "Best human partner by cell type (JSON)",
        "Alignment status", "Mapped human blocks (JSON)", "Mapped mouse bp",
        "Minimum reciprocal bp", "Comparison scope",
    ],
}


class HashReader:
    """Hash the compressed stream as gzip consumes it, including the trailer."""

    def __init__(self, raw):
        self.raw = raw
        self.digest = hashlib.sha256()

    def read(self, size):
        block = self.raw.read(size)
        self.digest.update(block)
        return block


def tally(stream, cat):
    rows = csv.reader(stream, delimiter="\t", strict=True)
    header = HEADERS[cat.source]
    if next(rows, None) != header:
        raise ValueError("unexpected catalogue header")
    index = header.index("Conservation")
    builds = ["hg38", "mm10"] if cat.source == "human" else ["mm10", "hg38"]
    scope = (f"Same {cat.target} coarse cell type" if cat.scope == "same"
             else f"All six {cat.target} coarse cell types")
    specific = cat.source.title() + "-specific"
    negative = ("Peak aligned; no mouse accessibility detected" if cat.source == "human"
                else "Peak aligned; no qualifying human accessibility detected")
    groups = {cell: Counter() for cell in CELLS}
    for row in rows:
        if len(row) != len(header) or row[4:6] != builds or row[-1] != scope or row[6] not in groups:
            raise ValueError(f"line {rows.line_num}: unexpected width, assemblies, scope or source type")
        outcome, evidence = row[index:index + 2]
        if outcome == "Conserved":
            key = "2"
        elif outcome in ("Missing contig alignment", "Conservation not determined"):
            key = "unresolved"
        elif outcome == specific and evidence == "Contig covered; peak did not align":
            key = "no_alignment"
        elif outcome == specific and evidence == negative:
            key = "1"
        else:
            raise ValueError(f"line {rows.line_num}: unexpected conservation decision or evidence")
        groups[row[6]][key] += 1
    return groups


def read_catalogue(raw, cat):
    compressed = HashReader(raw)
    with gzip.GzipFile(fileobj=compressed, mode="rb") as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
            groups = tally(stream, cat)
    actual = compressed.digest.hexdigest()
    if actual != cat.sha256:
        raise ValueError(f"compressed SHA-256 mismatch: expected {cat.sha256}, got {actual}")
    totals = sum(groups.values(), Counter())
    if tuple(totals[key] for key in BREADTH) != cat.totals:
        raise ValueError("unexpected catalogue totals")
    return groups


def rebuild(input_dir):
    """Stream one catalogue at a time. Only the small summary is buffered."""
    output = io.StringIO(newline="")
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow("source scope cell_type panel breadth count total fraction".split())
    sizes = {}
    for cat in CATALOGUES:
        try:
            with (urlopen(BASE + cat.path, timeout=120) if input_dir is None
                  else (input_dir / cat.filename).open("rb")) as raw:
                groups = read_catalogue(raw, cat)
        except (OSError, EOFError, ValueError, csv.Error, zlib.error, http.client.HTTPException) as exc:
            raise ValueError(f"{cat.filename}: {exc}") from exc
        for cell, counts in groups.items():
            total = counts.total()
            if not total or sizes.setdefault((cat.source, cell), total) != total:
                raise ValueError(f"{cat.filename}: missing or inconsistent denominator for {cell}")
            for key in BREADTH:
                writer.writerow([cat.source, cat.scope, cell, f"{cat.source},{cat.target}",
                                 key, counts[key], total, counts[key] / total])
        print(f"Verified {cat.filename}: {sum(cat.totals):,} memberships", file=sys.stderr)
    data = output.getvalue().encode("utf-8")
    actual = hashlib.sha256(data).hexdigest()
    if actual != SUMMARY_SHA256:
        raise ValueError(f"summary SHA-256 mismatch: expected {SUMMARY_SHA256}, got {actual}")
    return data


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--list-sources", action="store_true", help="print SHA-256 and URL; no network")
    mode.add_argument("--input-dir", type=Path, help="directory containing all four original .tsv.gz files")
    mode.add_argument("--download", action="store_true", help="stream about 1.41 GB from Oxford without caching")
    parser.add_argument("--out", type=Path, help="new summary TSV path (required for replay)")
    args = parser.parse_args(argv)
    if args.list_sources:
        if args.out:
            parser.error("--list-sources does not write a summary")
        for cat in CATALOGUES:
            print(f"{cat.sha256}\t{BASE}{cat.path}")
        return
    if not args.out:
        parser.error("replay requires --out")
    if args.out.exists() or args.out.is_symlink():
        parser.error("use a new output path")
    # Some mouse records contain large quoted JSON fields.
    previous = csv.field_size_limit(64 * 1024 * 1024)
    try:
        data = rebuild(args.input_dir)
        with args.out.open("xb") as handle:
            handle.write(data)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    finally:
        csv.field_size_limit(previous)
    print(f"{SUMMARY_SHA256}  {args.out}")


if __name__ == "__main__":
    main()
