"""Ungapped BED0 maps. A reciprocal hit must recover the same aligned bases."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
import csv
from dataclasses import dataclass
import gzip
from itertools import accumulate, chain


def op(path):
    return gzip.open(path, "rt", encoding="utf8") if path.suffix == ".gz" else path.open(encoding="utf8")


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def interval(chrom, lo, hi, sizes):
    lo, hi = int(lo), int(hi)
    check(chrom in sizes and 0 <= lo < hi <= sizes[chrom],
          f"Unknown contig or invalid interval: {chrom}:{lo}-{hi}")
    return chrom, lo, hi


class Index:
    """Index native peaks, not entire genomes or inter-block gaps."""
    def __init__(self, regions):
        grouped = defaultdict(list)
        for p in regions:
            grouped[p[0]].append(p)
        self.data = {}
        for chrom, peaks in grouped.items():
            peaks.sort()
            self.data[chrom] = (peaks, [p[1] for p in peaks],
                                list(accumulate((p[2] for p in peaks), max)))

    def query(self, region):
        chrom, start, end = region
        if chrom in self.data:
            peaks, starts, right = self.data[chrom]
            for i in range(bisect_right(right, start), bisect_left(starts, end)):
                if peaks[i][2] > start:
                    yield peaks[i]


@dataclass(frozen=True, order=True, slots=True)
class Block:
    src: tuple
    dst: tuple
    strand: str

    def flip(self):
        return Block(self.dst, self.src, self.strand)

    def clip(self, peak):
        chrom, start, end = self.src
        target, a, b = self.dst
        lo, hi = max(start, peak[1]), min(end, peak[2])
        if peak[0] != chrom or lo >= hi:
            return None
        first = a + lo - start if self.strand == "+" else b - (hi - start)
        return Block((chrom, lo, hi), (target, first, first + hi - lo), self.strand)

    def transform(self):
        # For '-' and half-open [lo,hi), the projected base is offset - 1 - x.
        offset = self.dst[1] - self.src[1] if self.strand == "+" else self.dst[2] + self.src[1]
        return self.src[0], self.dst[0], self.strand, offset


def chain_blocks(path, src_sizes, dst_sizes):
    """UCSC target side is the input; both strands become forward-genome coordinates."""
    active = False
    seen = set()
    with op(path) as stream:
        for line in stream:
            f = line.split()
            if not f or f[0].startswith("#"):
                continue
            if f[0] == "chain":
                check(not active and len(f) == 13, "Malformed or unterminated chain")
                _, score, c, n, sign, i, stop, q, m, direction, j, limit, key = f
                score, n, i, stop, m, j, limit = map(int, (score, n, i, stop, m, j, limit))
                check(key not in seen and score >= 0, "Duplicate chain ID or negative score")
                seen.add(key)
                check(src_sizes.get(c) == n and dst_sizes.get(q) == m,
                      f"Chain assembly/size mismatch: {c} -> {q}")
                check(0 <= i < stop <= n and 0 <= j < limit <= m and
                      sign in ("+", "-") and direction in ("+", "-"), "Invalid chain bounds")
                active = True
                continue
            check(active and len(f) in (1, 3), "Unexpected chain block")
            length = int(f[0])
            check(0 < length <= min(stop - i, limit - j), "Invalid block size")
            a = i if sign == "+" else n - i - length
            b = j if direction == "+" else m - j - length
            yield key, score, Block((c, a, a + length), (q, b, b + length),
                                    "+" if sign == direction else "-")
            i += length
            j += length
            if len(f) == 1:
                check((i, j) == (stop, limit), "Chain length mismatch")
                active = False
            else:
                x, y = map(int, f[1:])
                check(min(x, y) >= 0, "Negative gap")
                i += x
                j += y
    check(seen and not active, "Empty or truncated chain file")


def epo_blocks(path, src_sizes, dst_sizes, queries):
    header = "source_chrom source_start source_end target_chrom target_start target_end strand map_id"
    missing = {q for regions, _, _ in queries.data.values() for q in regions}
    with op(path) as stream:
        reader = csv.reader(stream, delimiter="\t")
        check(next(reader, None) == header.split(), "Invalid EPO paired-run header")
        for c, a, b, d, x, y, strand, key in reader:
            src = interval(c, a, b, src_sizes)
            dst = interval(d, x, y, dst_sizes)
            check(key and strand in ("+", "-") and src[2] - src[1] == dst[2] - dst[1],
                  "Invalid ungapped EPO run")
            requests = [q for q in queries.query(src) if q[1] <= src[1] and q[2] >= src[2]]
            check(requests, f"EPO run outside a successful query: {src}")
            missing.difference_update(requests)
            yield key, 0, Block(src, dst, strand)
    check(not missing, f"{len(missing)} EPO queries without paired runs")


def length(regions):
    right = total = 0
    for _, start, end in sorted(regions):
        total += max(0, end - max(start, right))
        right = max(right, end)
    return total


def coherent(blocks):
    """Merge duplicate/overlapping EPO queries only when their base maps agree."""
    merged = []
    for b in sorted(set(blocks)):
        if merged:
            a = merged[-1]
            if (a.dst[0], a.strand) != (b.dst[0], b.strand):
                return ()
            if b.src[1] < a.src[2]:
                if a.transform() != b.transform():
                    return ()
                merged[-1] = Block((a.src[0], a.src[1], max(a.src[2], b.src[2])),
                                   (a.dst[0], min(a.dst[1], b.dst[1]), max(a.dst[2], b.dst[2])),
                                   a.strand)
                continue
            if (a.dst[2] > b.dst[1] if a.strand == "+" else a.dst[1] < b.dst[2]):
                return ()
        merged.append(b)
    return tuple(merged)


@dataclass(frozen=True, slots=True)
class Placement:
    status: str
    blocks: tuple = ()
    ids: tuple = ()
    alternatives: tuple = ()

    def possible_reverse_bp(self, source):
        # Never combine bases from different tied chains into one qualifying hit.
        return max((length(c.src for b in runs if (c := b.flip().clip(source)))
                    for runs in self.alternatives), default=0)

    @property
    def bp(self):
        return sum(b.src[2] - b.src[1] for b in self.blocks)


def project(peaks, stream, queried=None):
    # Iterate the alignment once. Keep only portions intersecting native calls.
    index = Index(peaks)
    contigs = set()
    candidates = defaultdict(lambda: defaultdict(list))
    for key, score, block in stream:
        contigs.add(block.src[0])
        for peak in index.query(block.src):
            candidates[peak][key, score].append(block.clip(peak))
    result = {}
    for peak in peaks:
        choices = candidates.pop(peak, {})
        if queried is not None:
            if not any(r[1] <= peak[1] and r[2] >= peak[2] for r in queried.query(peak)):
                result[peak] = Placement("missing_query")
                continue
            blocks = coherent(b for runs in choices.values() for b in runs)
            status = "mapped" if blocks else ("ambiguous" if choices else "no_alignment")
            result[peak] = Placement(status, blocks, tuple(sorted(key for key, _ in choices)))
        elif not choices:
            result[peak] = Placement("no_alignment" if peak[0] in contigs else "missing_contig")
        else:
            ranks = {(length(b.src for b in blocks), score, key): tuple(sorted(blocks))
                     for (key, score), blocks in choices.items()}
            best = max(ranks)[:2]
            winners = [r for r in ranks if r[:2] == best]
            ids = tuple(sorted(r[2] for r in winners))
            distinct = {ranks[r] for r in winners}
            if len(distinct) == 1:
                result[peak] = Placement("mapped", distinct.pop(), ids)
            else:
                result[peak] = Placement("ambiguous", (), ids, tuple(sorted(distinct)))
    return result


def metrics(source, target, forward, reverse):
    # Express both sets of clipped blocks in source -> target orientation.
    left = [c.flip() for b in forward.blocks if (c := b.flip().clip(target))]
    right = [c for b in reverse.blocks if (c := b.flip().clip(source))]
    same = [part.src for a in left for b in right
            if a.transform() == b.transform() and (part := a.clip(b.src))]
    return length(b.src for b in left), length(b.src for b in right), length(same)


def candidates(forward, reverse, bidirectional=True):
    """Include reverse-only hits so failed reciprocity cannot imply absence."""
    result = defaultdict(set)
    directions = [(forward, reverse, False)]
    if bidirectional:
        directions.append((reverse, forward, True))
    for maps, other, flip in directions:
        index = Index(other)
        for peak, placement in maps.items():
            for block in chain(placement.blocks, *placement.alternatives):
                for match in index.query(block.dst):
                    a, b = (match, peak) if flip else (peak, match)
                    result[a].add(b)
    return result
