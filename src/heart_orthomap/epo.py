"""Offline conversion of Ensembl Compara EPO alignment/region JSON to paired runs."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from bisect import bisect_left, bisect_right
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path
from typing import Iterable, NamedTuple

from .peak_alignment import Block, coherent


class Interval(NamedTuple):
    chrom: str
    start: int
    end: int


class Run(NamedTuple):
    source_chrom: str
    source_start: int
    source_end: int
    target_chrom: str
    target_start: int
    target_end: int
    strand: str
    map_id: str


class Conversion(NamedTuple):
    runs: list[Run]
    coverage: list[Interval]


class _Sequence(NamedTuple):
    chrom: str
    start: int
    end: int
    strand: int
    seq: str


def _name(value, field):
    if not isinstance(value, str) or not re.fullmatch(r'[!-~]+', value) or '"' in value or value == ".":
        raise ValueError(f"invalid {field}")
    return value


def _integer(value, field):
    if type(value) is int or (isinstance(value, str) and re.fullmatch(r"-?[0-9]+", value)):
        return int(value)
    raise ValueError(f"expected integer {field}")


def _query(chrom, start, end):
    query = Interval(_name(chrom, "query chromosome"), _integer(start, "start"), _integer(end, "end"))
    if not 0 <= query.start < query.end:
        raise ValueError("expected a nonempty BED0 query")
    return query


def _sequence(row, assembly, allow_unlabelled):
    labels = [row[k] for k in ("assembly", "assembly_name") if k in row]
    if not labels and not allow_unlabelled:
        raise ValueError("missing assembly; verify the release before using --allow-unlabelled-assemblies")
    if any(label != assembly for label in labels):
        raise ValueError(f"assembly mismatch for {row['species']}: expected {assembly}")
    chrom = _name(row.get("seq_region"), "seq_region")
    if chrom == "Composite":
        raise ValueError("Composite records are not single genomic intervals")
    start = _integer(row.get("start"), "start") - 1
    end = _integer(row.get("end"), "end")
    strand = _integer(row.get("strand"), "strand")
    if strand not in (-1, 1):
        raise ValueError("strand must be 1 or -1")
    seq = row.get("seq")
    if not isinstance(seq, str) or not re.fullmatch("[ACGTRYSWKMBDHVN-]+", seq, re.I | re.ASCII):
        raise ValueError("expected aligned DNA seq with '-' gaps")
    if not 0 <= start < end or len(seq) - seq.count("-") != end - start:
        raise ValueError("invalid 1-based coordinates or ungapped length mismatch")
    return _Sequence(chrom, start, end, strand, seq)


def _runs(source: _Sequence, target: _Sequence, query: Interval):
    # Cursors are zero-based positions of the next non-gap base in alignment order.
    s = source.start if source.strand == 1 else source.end - 1
    t = target.start if target.strand == 1 else target.end - 1
    strand = "+" if source.strand == target.strand else "-"
    size = 0

    def interval():
        lo = s - size if source.strand == 1 else s + 1
        to = t - size if target.strand == 1 else t + 1
        return source.chrom, lo, lo + size, target.chrom, to, to + size, strand

    for a, b in zip(source.seq, target.seq, strict=True):
        if a != "-" and b != "-" and query.start <= s < query.end:
            size += 1
        elif size:
            yield interval()
            size = 0
        if a != "-":
            s += source.strand
        if b != "-":
            t += target.strand
    if size:
        yield interval()


def _placements(block, query, assemblies, allow_unlabelled):
    if not isinstance(block, dict) or "error" in block or block.get("method", "EPO") != "EPO":
        raise ValueError("expected an EPO block, not an error or another method")
    rows = block.get("alignments")
    if not isinstance(rows, list) or not rows:
        raise ValueError("missing or empty alignments")
    _, target_species = assemblies
    sources, targets = set(), set()
    width = None
    for row in rows:
        if not isinstance(row, dict) or "error" in row:
            raise ValueError("invalid alignment record")
        species = _name(row.get("species"), "species")
        if species not in assemblies:  # Ancestral nodes and other species are not placements.
            continue
        record = _sequence(row, assemblies[species], allow_unlabelled)
        if width is not None and len(record.seq) != width:
            raise ValueError("unequal alignment widths")
        width = len(record.seq)
        if species == target_species:
            targets.add(record)
        elif record.chrom == query.chrom and record.start < query.end and record.end > query.start:
            sources.add(record)
    if len(sources) != 1:
        raise ValueError(f"expected one source overlapping the query, found {len(sources)}")
    source = sources.pop()
    for target in targets:
        placement = sorted(_runs(source, target, query))
        if placement:
            yield placement


def _validate_overlaps(responses):
    """Every active request must report the same set of base transforms, gaps included."""
    events = defaultdict(list)
    for i, (query, paths) in enumerate(responses):
        events[query.chrom, query.start].append((i, None, 1))
        events[query.chrom, query.end].append((i, None, -1))
        for path in paths:
            for run in path:
                transform = Block(run[:3], run[3:6], run[6]).transform()
                events[query.chrom, run[1]].append((i, transform, 1))
                events[query.chrom, run[2]].append((i, transform, -1))

    # Count each (transform, request) once, even for duplicate or overlapping
    # blocks. Between endpoints agreement means every possible pair is present.
    active = defaultdict(dict)
    windows = pairs = 0
    for chrom, pos in sorted(events):
        for i, transform, delta in events[chrom, pos]:
            if transform is None:
                windows += delta
                continue
            owners = active[transform]
            count = owners.get(i, 0)
            if not count:
                pairs += 1
            if count + delta:
                owners[i] = count + delta
            else:
                pairs -= 1
                del owners[i]
                if not owners:
                    del active[transform]
        if pairs != windows * len(active):
            raise ValueError(f"overlapping EPO queries disagree on gaps or placements at {chrom}:{pos}")


def _shared_paths(groups):
    """Group paths linked by an identical run, including links through a third query."""
    owners = defaultdict(list)
    for i, (_, path) in enumerate(groups):
        for run in path:
            owners[run].append(i)
    while owners:
        _, pending = owners.popitem()
        seen = set()
        observations = []
        while pending:
            i = pending.pop()
            if i not in seen:
                seen.add(i)
                originals, path = groups[i]
                observations.extend(originals)
                for run in path:
                    pending.extend(owners.pop(run, ()))
        yield observations, path if len(seen) == 1 else _merge_paths(observations)


def _merge_paths(group):
    blocks = coherent(Block(run[:3], run[3:6], run[6]) for _, path in group for run in path)
    if not blocks:
        raise ValueError("distinct placements share an identical run but disagree")

    # Keep each original window independently verifiable in the paired-run TSV.
    cuts = sorted({pos for query, _ in group for pos in (query.start, query.end)})
    result = []
    for block in blocks:
        chrom, start, end = block.src
        for stop in cuts[bisect_right(cuts, start):bisect_left(cuts, end)] + [end]:
            part = block.clip((chrom, start, stop))
            result.append((*part.src, *part.dst, part.strand))
            start = stop
    return result


def convert(responses: Iterable[tuple[Interval, list]], *, source_species: str,
            target_species: str, source_assembly: str, target_assembly: str,
            allow_unlabelled_assemblies: bool = False) -> Conversion:
    """Validate (original BED0 query, decoded REST array) pairs. Fail closed on uncertainty."""
    assemblies = {_name(source_species, "source species"): _name(source_assembly, "source assembly"),
                  _name(target_species, "target species"): _name(target_assembly, "target assembly")}
    if len(assemblies) != 2:
        raise ValueError("source and target species must differ")
    coverage = set()
    requests = []
    for index, (bounds, blocks) in enumerate(responses, 1):
        query = _query(*bounds)
        if not isinstance(blocks, list) or not blocks:
            raise ValueError(f"query {index}: expected a nonempty EPO JSON array, not an API error")
        paths = set()
        for number, block in enumerate(blocks, 1):
            try:
                for placement in _placements(block, query, assemblies, allow_unlabelled_assemblies):
                    paths.add(tuple(placement))
            except ValueError as exc:
                raise ValueError(f"query {index}, block {number}: {exc}") from exc
        if not paths:
            raise ValueError(f"query {index}: no paired bases for requested species; coverage unresolved")
        # Distinct alternatives sharing a run within one response cannot be
        # assigned an unambiguous path ID. Separate blocks need not span the query.
        if len(paths) > 1:
            owners = {}
            for path in paths:
                for run in path:
                    if owners.setdefault(run, path) is not path:
                        raise ValueError(f"distinct placements share an identical run but disagree at {query}")
        requests.append((query, paths))
        coverage.add(query)
    if not coverage:
        raise ValueError("no queries")
    if len(requests) > 1:
        _validate_overlaps(requests)
    groups = [([(query, path)], path) for query, paths in requests for path in paths]
    # Splitting at a query edge can expose a run identical to a shorter request.
    # Each additional pass must combine groups, so this terminates.
    while True:
        merged = list(_shared_paths(groups))
        if len(merged) == len(groups):
            break
        groups = merged
    runs = []
    for _, placement in groups:
        # Hash the complete ordered path, never just a block ID or chromosome pair.
        key = json.dumps([list(assemblies.items()), placement], separators=(",", ":"))
        map_id = "epo_" + hashlib.sha256(key.encode()).hexdigest()[:32]
        runs.extend(Run(*run, map_id) for run in placement)
    # Never union adjacent or overlapping requests into a larger, unqueried window.
    return Conversion(sorted(runs), sorted(coverage))


def _read(path, digest=None):
    content = path.read_bytes()
    if digest is not None and hashlib.sha256(content).hexdigest() != digest:
        raise ValueError(f"{path}: SHA-256 mismatch")
    try:
        return json.loads(content)
    except ValueError as exc:
        raise ValueError(f"{path}: invalid JSON: {exc}") from exc


def _batch(path):
    with path.open(encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        if next(rows, None) != ["source_chrom", "source_start", "source_end", "path", "sha256"]:
            raise ValueError("expected manifest header: source_chrom source_start source_end path sha256 (TSV)")
        for row in rows:
            if len(row) != 5 or not row[3]:
                raise ValueError(f"invalid manifest row {rows.line_num}")
            yield _query(*row[:3]), _read(path.parent / row[3], row[4])


def _write(result, out, coverage_out):
    # Never overwrite a previous run or an input. Roll back newly created files on I/O errors.
    with ExitStack() as cleanup:
        for path, header, rows in [(out, Run._fields, result.runs), (coverage_out, None, result.coverage)]:
            with path.open("x", encoding="utf-8", newline="") as stream:
                cleanup.callback(path.unlink, missing_ok=True)
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                if header:
                    writer.writerow(header)
                writer.writerows(rows)
        cleanup.pop_all()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--input", type=Path, help="Saved alignment/region JSON array")
    inputs.add_argument("--manifest", type=Path, help="BED0 queries, JSON paths and SHA-256 pins (TSV)")
    parser.add_argument("--query", nargs=3, metavar=("CHROM", "START", "END"), help="Original BED0 request")
    for role in ("source", "target"):
        parser.add_argument(f"--{role}-species", required=True)
        parser.add_argument(f"--{role}-assembly", required=True)
    parser.add_argument("--allow-unlabelled-assemblies", action="store_true",
                        help="I verified the assembly pins externally for records lacking labels")
    parser.add_argument("--out", required=True, type=Path, help="New paired-run TSV")
    parser.add_argument("--coverage-out", required=True, type=Path, help="New query BED3, no header")
    args = parser.parse_args(argv)
    if bool(args.input) != bool(args.query):
        parser.error("use --input with --query, or --manifest alone")
    try:
        responses = _batch(args.manifest) if args.manifest else [(_query(*args.query), _read(args.input))]
        result = convert(responses, source_species=args.source_species, target_species=args.target_species,
                         source_assembly=args.source_assembly, target_assembly=args.target_assembly,
                         allow_unlabelled_assemblies=args.allow_unlabelled_assemblies)
        _write(result, args.out, args.coverage_out)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
