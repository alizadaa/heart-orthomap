import hashlib
import io
import itertools
import json
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from heart_orthomap.epo import Interval, convert, main


PINS = dict(source_species="alpha", source_assembly="A1", target_species="beta", target_assembly="B2")
QUERY = Interval("scaf_1", 10, 15)
SOURCE = dict(species="alpha", assembly="A1", seq_region="scaf_1",
              start=11, end=15, strand=1, seq="AC-GTN")
TARGET = dict(species="beta", assembly="B2", seq_region="Z",
              start=21, end=25, strand=-1, seq="ATCG-N")


def block(*records):
    return {"alignments": list(records)}


def paired(*records, query=QUERY, **options):
    return convert([(query, [block(*records)])], **(PINS | options))


def segment(start, seq, strand=1, shift=0, chrom="Z"):
    """A forward-source block with a fixed target transform on either strand."""
    size = len(seq.replace("-", ""))
    lo = (100 + start if strand == 1 else 100 - start - size) + shift
    return block(dict(SOURCE, start=start + 1, end=start + len(seq), seq="A" * len(seq)),
                 dict(TARGET, seq_region=chrom, start=lo + 1, end=lo + size,
                      strand=strand, seq=seq))


class EpoTests(unittest.TestCase):
    def test_gaps_clipped_on_source_and_reverse_target(self):
        query = Interval("scaf_1", 11, 17)
        result = paired(TARGET, SOURCE, query=query)
        self.assertEqual(result.coverage, [query])  # Includes the hole and unaligned flank.
        self.assertEqual([r[:-1] for r in result.runs], [
            ("scaf_1", 11, 12, "Z", 23, 24, "-"),
            ("scaf_1", 12, 13, "Z", 21, 22, "-"),
            ("scaf_1", 14, 15, "Z", 20, 21, "-"),
        ])
        self.assertEqual(len({r.map_id for r in result.runs}), 1)

    def test_all_orientations_and_clips_against_base_pairs(self):
        # Includes terminal gaps, a double gap, masked bases and coordinate zero.
        left = "-aC--GtN-"
        right = "T-C--A-RG"

        def positions(seq, offset, strand):
            bases = list(range(offset, offset + len(seq.replace("-", ""))))[::strand]
            it = iter(bases)
            return [next(it) if c != "-" else None for c in seq]

        for a, b in itertools.product([1, -1], repeat=2):
            source = dict(SOURCE, start=1, end=5, strand=str(a), seq=left)
            target = dict(TARGET, strand=b, seq=right)
            pairs = list(zip(positions(left, 0, a), positions(right, 20, b)))
            for lo, hi in itertools.combinations(range(6), 2):
                query = Interval("scaf_1", lo, hi)
                expected = sorted((s, t) for s, t in pairs if s is not None and t is not None and lo <= s < hi)
                if not expected:
                    with self.assertRaisesRegex(ValueError, "no paired"):
                        paired(source, target, query=query)
                    continue
                actual = []
                for r in paired(source, target, query=query).runs:
                    self.assertEqual(r.strand, "+" if a == b else "-")
                    self.assertEqual(r.source_end - r.source_start, r.target_end - r.target_start)
                    actual.extend(zip(range(r.source_start, r.source_end),
                                      range(r.target_start, r.target_end)[::a * b]))
                self.assertEqual(actual, expected)

    def test_placements_are_distinct_deterministic_and_deduplicated(self):
        shifted = dict(TARGET, start=22, end=26)
        alt = dict(TARGET, seq_region="W", strand=1)
        other = {"species": "Ancestor[2]"}
        rows = [SOURCE, TARGET, shifted, alt, other, TARGET, dict(SOURCE, seq_region="X")]
        first = paired(*rows)
        response = [block(*reversed(rows)), block(SOURCE, TARGET)]
        self.assertEqual(first, convert([(QUERY, response)] * 2, **PINS))
        self.assertEqual(len(first.runs), 9)
        self.assertEqual(len({r[:-1] for r in first.runs}), 9)
        self.assertEqual(len({r.map_id for r in first.runs}), 3)
        for key in {r.map_id for r in first.runs}:
            path = [r for r in first.runs if r.map_id == key]
            self.assertEqual(len(path), 3)
            self.assertEqual(len({(r.source_chrom, r.target_chrom, r.strand) for r in path}), 1)

    def test_ambiguous_source_or_shared_run_does_not_choose_a_winner(self):
        with self.assertRaisesRegex(ValueError, "found 2"):
            paired(SOURCE, dict(SOURCE, start=12, end=16), TARGET)
        with self.assertRaisesRegex(ValueError, "share an identical run"):
            paired(SOURCE, TARGET, dict(TARGET, seq="ATC-GN"))

    def test_nested_queries_deduplicate_clipped_gapped_paths(self):
        inner = Interval("scaf_1", 11, 15)
        for strand in (1, -1):
            target = dict(TARGET, strand=strand)
            rows = [(q, [block(SOURCE, target)]) for q in (QUERY, inner)]
            result = convert(rows, **PINS)
            self.assertEqual(result, convert(rows[::-1], **PINS))
            self.assertEqual(result, convert(rows * 2, **PINS))
            self.assertEqual(result.coverage, [QUERY, inner])
            self.assertEqual(len({r.map_id for r in result.runs}), 1)
            targets = [20, 21, 23, 24] if strand == 1 else [24, 23, 21, 20]
            self.assertEqual([r[:-1] for r in result.runs], [
                ("scaf_1", s, s + 1, "Z", t, t + 1, "+" if strand == 1 else "-")
                for s, t in zip([10, 11, 12, 14], targets)
            ])

    def test_partial_overlap_preserves_both_flanks_and_query_boundaries(self):
        left, right = Interval("scaf_1", 10, 13), Interval("scaf_1", 12, 15)
        rows = [(q, [block(SOURCE, TARGET)]) for q in (left, right)]
        result = convert(rows, **PINS)
        self.assertEqual(result, convert(reversed(rows), **PINS))
        self.assertEqual(result.runs, paired(SOURCE, TARGET).runs)
        self.assertEqual(result.coverage, [left, right])

    def test_overlapping_queries_cannot_hide_a_conflicting_gap(self):
        rows = [(QUERY, [block(SOURCE, TARGET)]),
                (Interval("scaf_1", 10, 14), [block(SOURCE, dict(TARGET, seq="ATC-GN"))])]
        for responses in (rows, rows[::-1]):
            with self.assertRaisesRegex(ValueError, "disagree"):
                convert(responses, **PINS)

    def test_overlap_without_identical_run_rejects_extra_bases_or_changed_placement(self):
        left, right = Interval("scaf_1", 0, 10), Interval("scaf_1", 3, 13)
        for strand in (1, -1):
            whole = segment(0, "A" * 10, strand)
            other = segment(3, "A" * 10, strand)
            for first, second in [
                (segment(0, "AAAAA-----", strand), other),
                (segment(0, "AAA-------", strand), other),  # no paired overlap
                (whole, segment(3, "A" * 10, strand, shift=1)),
                (whole, segment(3, "A" * 10, -strand)),
                (whole, segment(3, "A" * 10, strand, chrom="W")),
            ]:
                rows = [(left, [first]), (right, [second])]
                for order in (rows, rows[::-1]):
                    with self.subTest(order=order), self.assertRaisesRegex(ValueError, "disagree"):
                        convert(order, **PINS)

    def test_overlap_compares_complete_responses_including_split_blocks(self):
        for strand in (1, -1):
            left = (Interval("scaf_1", 0, 10), [segment(0, "A" * 10, strand)])
            right = (Interval("scaf_1", 3, 13),
                     [segment(3, "AAA", strand), segment(6, "A" * 7, strand)])
            self.assertEqual(convert([left, right], **PINS), convert([right, left], **PINS))
            # One block contains two runs; the other response splits them across blocks.
            gapped = (left[0], [segment(0, "AAAAA--AAA", strand)])
            split = (Interval("scaf_1", 0, 12),
                     [segment(0, "AAAAA", strand),
                      segment(7, "AAAAA", strand, shift=-2 * strand)])
            self.assertEqual(convert([gapped, split], **PINS), convert([split, gapped], **PINS))

    def test_duplicate_windows_compare_distinct_placement_sets(self):
        q = Interval("scaf_1", 0, 10)
        a, b = segment(0, "A" * 10), segment(0, "A" * 10, shift=1)
        rows = [(q, [a, a, b]), (q, [a, b])]
        self.assertEqual(len(convert(rows, **PINS).runs), 2)
        with self.assertRaisesRegex(ValueError, "disagree"):
            convert([rows[0], (q, [a])], **PINS)

    def test_assembly_pins(self):
        unlabelled = {k: v for k, v in SOURCE.items() if k != "assembly"}
        with self.assertRaisesRegex(ValueError, "missing assembly"):
            paired(unlabelled, TARGET)
        self.assertEqual(paired(unlabelled, TARGET, allow_unlabelled_assemblies=True),
                         paired(SOURCE, TARGET))
        for row in (dict(TARGET, assembly_name="B1"), dict(TARGET, assembly=None)):
            with self.assertRaisesRegex(ValueError, "assembly mismatch"):
                paired(SOURCE, row, allow_unlabelled_assemblies=True)
        with self.assertRaisesRegex(ValueError, "assembly mismatch"):
            paired(SOURCE, TARGET, source_assembly="A2")
        with self.assertRaisesRegex(ValueError, "must differ"):
            paired(SOURCE, TARGET, target_species="alpha")

    def test_invalid_records(self):
        for change in ({"start": 0}, {"end": 19}, {"start": "21.0"}, {"end": 24},
                       {"strand": 0}, {"strand": None}, {"strand": True}, {"strand": 1.0},
                       {"seq": "A.CG-N"}, {"seq": ""}, {"seq": "ATCGN"}, {"seq": "------"},
                       {"seq_region": "a\tb"}, {"seq_region": "Composite"}, {"species": None}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                paired(SOURCE, TARGET, dict(TARGET, **change))
        for query in [("scaf_1", -1, 15), ("scaf_1", 11, 11), ("scaf_1", 15, 16), ("X", 0, 15)]:
            with self.assertRaises(ValueError):
                paired(SOURCE, TARGET, query=query)

    def test_errors_or_no_pair_are_not_negatives(self):
        with self.assertRaisesRegex(ValueError, "no queries"):
            convert([], **PINS)
        for response in (None, [], {"error": "no alignment available"}, [block()], [block(SOURCE)],
                         [block(TARGET)], [block(SOURCE, TARGET), {"error": "timeout"}],
                         [dict(block(SOURCE, TARGET), method="LASTZ_NET")]):
            with self.subTest(response=response), self.assertRaises(ValueError):
                convert([(QUERY, [block(SOURCE, TARGET)]), (QUERY, response)], **PINS)

    def test_query_boundaries_are_not_unioned(self):
        queries = [Interval("scaf_1", 10, 12), Interval("scaf_1", 12, 15), Interval("scaf_1", 14, 18)]
        result = convert([(q, [block(SOURCE, TARGET)]) for q in reversed(queries)], **PINS)
        self.assertEqual(result.coverage, queries)
        self.assertFalse(any(q.start <= 11 and q.end >= 13 for q in result.coverage))


class EpoCliTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.raw = self.root / "example.json"
        self.raw.write_text(json.dumps([block(SOURCE, TARGET)]))
        self.runs = self.root / "runs.tsv"
        self.bed = self.root / "queries.bed"
        self.common = ["--source-species", "alpha", "--target-species", "beta",
                       "--source-assembly", "A1", "--target-assembly", "B2",
                       "--out", str(self.runs), "--coverage-out", str(self.bed)]
        self.single = ["--input", str(self.raw), "--query", "scaf_1", "10", "15"]

    def rejected(self, args):
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as err:
            main(self.common + args)
        self.assertEqual(err.exception.code, 2)
        self.assertFalse(self.runs.exists())

    def test_contract(self):
        main(self.common + self.single)
        lines = self.runs.read_bytes().decode().split("\n")
        self.assertEqual(lines[0], "source_chrom\tsource_start\tsource_end\ttarget_chrom\t"
                                   "target_start\ttarget_end\tstrand\tmap_id")
        self.assertEqual(len(lines), 5)
        self.assertTrue(lines[1].startswith("scaf_1\t10\t12\tZ\t23\t25\t-\tepo_"))
        self.assertEqual(self.bed.read_bytes(), b"scaf_1\t10\t15\n")

    def test_no_partial_output_or_overwrite(self):
        self.rejected(self.single[:2])
        for invalid in ("", "{", "[]", '{"error":"HTTP 400"}'):
            self.raw.write_text(invalid)
            self.rejected(self.single)
            self.assertFalse(self.bed.exists())
        self.raw.write_text(json.dumps([block(SOURCE, TARGET)]))
        self.bed.write_text("existing")
        self.rejected(self.single)
        self.assertEqual(self.bed.read_text(), "existing")

    def test_manifest_pins_and_late_failure(self):
        path = self.root / "queries.tsv"
        args = ["--manifest", str(path)]
        digest = hashlib.sha256(self.raw.read_bytes()).hexdigest()
        header = "source_chrom\tsource_start\tsource_end\tpath\tsha256\n"
        rows = f"scaf_1\t12\t15\texample.json\t{digest}\nscaf_1\t10\t12\texample.json\t"
        path.write_text(header + rows + "wrong\n")
        self.rejected(args)
        self.assertFalse(self.bed.exists())
        path.write_text(header + rows + digest + "\n")
        main(self.common + args)
        self.assertEqual(self.bed.read_text(), "scaf_1\t10\t12\nscaf_1\t12\t15\n")

    def test_overlapping_manifest(self):
        path = self.root / "queries.tsv"
        digest = hashlib.sha256(self.raw.read_bytes()).hexdigest()
        path.write_text("source_chrom\tsource_start\tsource_end\tpath\tsha256\n"
                        f"scaf_1\t11\t15\texample.json\t{digest}\n"
                        f"scaf_1\t10\t15\texample.json\t{digest}\n")
        main(self.common + ["--manifest", str(path)])
        lines = self.runs.read_text().splitlines()
        self.assertEqual([line.split("\t")[1:3] for line in lines[1:]],
                         [["10", "11"], ["11", "12"], ["12", "13"], ["14", "15"]])
        self.assertEqual(self.bed.read_text(), "scaf_1\t10\t15\nscaf_1\t11\t15\n")
