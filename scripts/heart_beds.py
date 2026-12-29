#!/usr/bin/env python3
"""Prepare pooled native heart BEDs and a fresh reciprocal-chain ATAC plan."""

import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import zlib

if __package__:
    from . import rebuild_heart_atac as replay
else:
    import rebuild_heart_atac as replay


UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/"
BUILDS = {"human": "hg38", "mouse": "mm10"}
FORWARD = "hg38ToMm10.over.chain.gz"
REVERSE = "mm10ToHg38.over.chain.gz"
# SHA-256 of the unmodified downloads, including compressed chain bytes.
REFERENCES = {
    "hg38.chrom.sizes": "e1d9152418038457a959e949d99c9caf7ae3e4f87cfbb4ffe7d8b9a54ba1202b",
    "hg38.chromAlias.txt": "17b722eba14273aa36b9b490762f9ef079af298f0fadf9669623fbf96493c802",
    "mm10.chrom.sizes": "55463d59f400b2c8260d100f4b521800ee773fa9711fe3f6dad9c7887db2574f",
    "mm10.chromAlias.txt": "72a577fbe489144037c396eae1a56816349bb9a511fc6002c48da1ee6a854645",
    FORWARD: "5493fa0c90d5bf56ea64a2787ebafbc49f7fc33b682b6db17b6d3a4bcb939339",
    REVERSE: "78368ce28c5ccb0006b34889d652f4148b3900ac6805cd515d23b00c9773940e",
}
SAME = tuple(cat for cat in replay.CATALOGUES if cat.scope == "same")
# Frozen same-scope memberships in replay.CELLS order, not unique coordinates.
MEMBERSHIPS = {
    "human": (1595671, 847277, 269086, 1441039, 1742711, 499499),
    "mouse": (557314, 545355, 550426, 311339, 549637, 197938),
}


def list_sources():
    for cat in SAME:
        print("sha256", cat.sha256, replay.BASE + cat.path)
    for name, pin in REFERENCES.items():
        chain = name in (FORWARD, REVERSE)
        directory = "liftOver" if chain else "bigZips"
        print("sha256", pin, f"{UCSC}{name[:4]}/{directory}/{name}")


def copy_reference(src, dest, pin):
    sha = hashlib.sha256()
    with src.open("rb") as raw, dest.open("xb") as out:
        for block in iter(lambda: raw.read(1024 * 1024), b""):
            out.write(block)
            sha.update(block)
    if sha.hexdigest() != pin:
        raise ValueError(f"{src.name}: SHA256 mismatch, expected {pin}, got {sha.hexdigest()}")
    return sha.hexdigest()


def read_contigs(sizes_path, aliases_path):
    """UCSC bigZips: canonical sequence first, then a variable number of aliases."""
    sizes = {}
    with sizes_path.open(encoding="utf-8") as stream:
        for n, line in enumerate(stream, 1):
            fields = line.split()
            if not fields or line.startswith("#"):
                continue
            if (len(fields) != 2 or fields[0] in sizes or ":" in fields[0]
                    or not fields[1].isascii() or not fields[1].isdigit() or int(fields[1]) <= 0):
                raise ValueError(f"{sizes_path.name}:{n}: invalid or duplicate size")
            sizes[fields[0]] = int(fields[1])
    if not sizes:
        raise ValueError("empty chromosome sizes")
    # Some sized contigs do not have a chromAlias row.
    names = {chrom: chrom for chrom in sizes}
    with aliases_path.open(encoding="utf-8") as stream:
        for n, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            chrom, *aliases = line.rstrip("\r\n").split("\t")
            if chrom not in sizes or not aliases:
                raise ValueError(f"{aliases_path.name}:{n}: invalid alias row for {chrom!r}")
            for alias in aliases:
                if not alias or alias.strip() != alias or names.setdefault(alias, chrom) != chrom:
                    raise ValueError(f"{aliases_path.name}:{n}: ambiguous or invalid alias {alias!r}")
    return sizes, names


def split_rows(stream, cat, sizes, names, beds):
    rows = csv.reader(stream, delimiter="\t", strict=True)
    header = replay.HEADERS[cat.source]
    if next(rows, None) != header:
        raise ValueError(f"{cat.filename}: wrong header")
    builds = [BUILDS[cat.source], BUILDS[cat.target]]
    scope = f"Same {cat.target} coarse cell type"
    counts, observed = Counter(), Counter()
    for row in rows:
        if (len(row) != len(header) or row[4:6] != builds or row[6] not in beds or row[-1] != scope
                or not row[0] or not row[0].isprintable()):
            raise ValueError(f"{cat.filename}:{rows.line_num}: invalid row, assemblies, group or scope")
        peak, raw, start, end = row[:4]
        chrom = names.get(raw)
        if chrom is None:
            raise ValueError(f"{cat.filename}:{rows.line_num}: unknown {builds[0]} contig {raw!r}")
        if not (start.isascii() and start.isdigit() and end.isascii() and end.isdigit()
                and 0 <= int(start) < int(end) <= sizes[chrom]):
            raise ValueError(f"{cat.filename}:{rows.line_num}: invalid BED interval {raw}:{start}-{end}")
        cell = row[6]
        beds[cell].write(f"{chrom}\t{start}\t{end}\t{peak}\n")
        counts[cell] += 1
        observed[raw] += 1
    return counts, {raw: {"chrom": names[raw], "rows": n} for raw, n in observed.items()}


def convert(src, cat, dest):
    assembly = BUILDS[cat.source]
    sizes_file = f"{assembly}.chrom.sizes"
    sizes, names = read_contigs(dest / sizes_file, dest / f"{assembly}.chromAlias.txt")
    samples = []
    with ExitStack() as stack:
        beds = {}
        for cell in replay.CELLS:
            sid = f"{cat.source}_{cell}"
            bed = f"{sid}.bed"
            samples.append(dict(id=sid, cell_type=cell, stage="pooled", bed=bed))
            beds[cell] = stack.enter_context((dest / bed).open("x", encoding="utf-8", newline=""))
        with src.open("rb") as handle:
            raw = replay.HashReader(handle)
            with gzip.GzipFile(fileobj=raw, mode="rb") as gz:
                with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
                    counts, observed = split_rows(stream, cat, sizes, names, beds)
        if raw.digest.hexdigest() != cat.sha256:
            raise ValueError(f"{cat.filename}: compressed SHA-256 mismatch")
        if (tuple(counts[cell] for cell in replay.CELLS) != MEMBERSHIPS[cat.source]
                or counts.total() != sum(cat.totals)):
            raise ValueError(f"{cat.filename}: unexpected membership counts: {dict(counts)}")
    return dict(assembly=assembly, sizes=sizes_file, samples=samples), dict(counts=counts, contigs=observed)


def prepare(input_dir, out):
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"use a new output directory: {out}")
    plan = dict(method="chain", min_bp=20, species={},
                maps=[dict(source="human", target="mouse", forward=FORWARD, reverse=REVERSE)])
    hashes, memberships = {}, {}
    # Keep unverified rows out of the final directory, even on a late hash failure.
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "prepared"
        dest.mkdir()
        for name, pin in REFERENCES.items():
            hashes[name] = copy_reference(input_dir / name, dest / name, pin)
        previous = csv.field_size_limit(64 * 1024 * 1024)
        try:
            for cat in SAME:
                spec, audit = convert(input_dir / cat.filename, cat, dest)
                plan["species"][cat.source] = spec
                memberships[cat.source] = audit
                hashes[cat.filename] = cat.sha256
        finally:
            csv.field_size_limit(previous)
        receipt = dict(inputs_sha256=hashes, memberships=memberships)
        for filename, payload in [("receipt.json", receipt), ("plan.json", plan)]:
            (dest / filename).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        dest.rename(out)
    return receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list-sources", action="store_true", help="print algorithm, checksum and URL")
    parser.add_argument("--input-dir", type=Path, help="directory containing the eight original files")
    parser.add_argument("--out", type=Path, help="fresh directory for BEDs, references, plan and receipt")
    args = parser.parse_args(argv)
    if args.list_sources and args.input_dir is None and args.out is None:
        return list_sources()
    if args.list_sources or args.input_dir is None or args.out is None:
        parser.error("supply --input-dir and --out, or --list-sources alone")
    try:
        receipt = prepare(args.input_dir, args.out)
    except (OSError, ValueError, EOFError, csv.Error, zlib.error) as exc:
        parser.error(str(exc))
    for source, audit in receipt["memberships"].items():
        print(f"{source}: {sum(audit['counts'].values()):,} memberships")
    print(args.out / "plan.json")


if __name__ == "__main__":
    main()
