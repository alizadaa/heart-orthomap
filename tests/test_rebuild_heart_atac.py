"""Offline checks for the historical catalogue replay. No peak data required."""

import contextlib
import csv
import gzip
import hashlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from scripts import rebuild_heart_atac as replay


DATA = Path(__file__).resolve().parents[1] / "docs" / "data"


def record(cat, decision, evidence, cell="Epicardium"):
    row = ["p1", "chr1", "0", "30"]
    if cat.source == "human":
        row += ["hg38", "mm10", cell, "fine"]
        tail = ["", "", ""]
    else:
        row += ["mm10", "hg38", cell, "fine", "stage", "sample", "source"]
        tail = ["", "", '{"p":1}', "", "[]", "30", "20"]
    scope = (f"Same {cat.target} coarse cell type" if cat.scope == "same"
             else f"All six {cat.target} coarse cell types")
    return row + [decision, evidence] + tail + [scope]


def table(cat, rows):
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(replay.HEADERS[cat.source])
    writer.writerows(rows)
    stream.seek(0)
    return stream


def fixture(cat):
    specific = cat.source.title() + "-specific"
    negative = ("Peak aligned; no mouse accessibility detected" if cat.source == "human"
                else "Peak aligned; no qualifying human accessibility detected")
    rows = [record(cat, "Conserved", "hit", cell) for cell in reversed(replay.CELLS)]
    rows += [record(cat, specific, negative),
             record(cat, specific, "Contig covered; peak did not align"),
             record(cat, "Missing contig alignment", "missing"),
             record(cat, "Conservation not determined", "unknown")]
    if cat.source == "mouse":
        rows[0][15] = '{"large":"' + "x" * 200000 + '"}'
    return gzip.compress(table(cat, rows).getvalue().encode(), mtime=0)


def expected_summary():
    lines = ["source\tscope\tcell_type\tpanel\tbreadth\tcount\ttotal\tfraction"]
    for source, panel in (("human", "human,mouse"), ("mouse", "mouse,human")):
        for scope in ("same", "any"):
            for cell in sorted(replay.CELLS):
                counts = (1, 1, 1, 2) if cell == "Epicardium" else (0, 1, 0, 0)
                for key, count in zip(("1", "2", "no_alignment", "unresolved"), counts):
                    total = sum(counts)
                    lines.append(f"{source}\t{scope}\t{cell}\t{panel}\t{key}\t{count}\t{total}\t{count/total}")
    return ("\n".join(lines) + "\n").encode()


class ReplayTests(unittest.TestCase):
    def test_release_pins_and_totals(self):
        notes = (DATA / "atac_heart.md").read_text(encoding="utf-8")
        data = (DATA / "atac_heart.tsv").read_bytes()
        self.assertEqual(hashlib.sha256(data).hexdigest(), replay.SUMMARY_SHA256)
        rows = list(csv.DictReader(io.StringIO(data.decode()), delimiter="\t"))
        self.assertEqual(len(rows), 96)
        listing = io.StringIO()
        with patch.object(replay, "urlopen") as request, contextlib.redirect_stdout(listing):
            replay.main(["--list-sources"])
            request.assert_not_called()
        self.assertEqual(len(listing.getvalue().splitlines()), 4)
        for cat in replay.CATALOGUES:
            self.assertIn(f"{cat.sha256}  {cat.filename}", notes)
            self.assertIn(f"{cat.sha256}\t{replay.BASE}{cat.path}\n", listing.getvalue())
            group = [r for r in rows if (r["source"], r["scope"]) == (cat.source, cat.scope)]
            self.assertEqual({r["cell_type"] for r in group}, set(replay.CELLS))
            self.assertEqual(tuple(sum(int(r["count"]) for r in group if r["breadth"] == key)
                                   for key in replay.BREADTH), cat.totals)

    def test_schema_and_decisions_fail_closed(self):
        for cat in replay.CATALOGUES:
            row = record(cat, "Conserved", "hit")
            bad = [row[:-1], row + [""], record(cat, "new", "hit"),
                   record(cat, cat.source.title() + "-specific", "new"),
                   record(cat, cat.target.title() + "-specific", "Contig covered; peak did not align")]
            for index in (4, 5, 6, -1):
                changed = row.copy()
                changed[index] = "changed"
                bad.append(changed)
            for item in bad:
                with self.subTest(cat=cat.filename, item=item), self.assertRaises(ValueError):
                    replay.tally(table(cat, [item]), cat)
            with self.assertRaisesRegex(ValueError, "header"):
                replay.tally(io.StringIO("Conservation\tEvidence\n"), cat)


class ReplayCliTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "result.tsv"
        self.local = ["--input-dir", str(self.root), "--out", str(self.out)]
        cats = []
        for cat in replay.CATALOGUES:
            data = fixture(cat)
            (self.root / cat.filename).write_bytes(data)
            cats.append(cat._replace(sha256=hashlib.sha256(data).hexdigest(), totals=(1, 6, 1, 2)))
        self.last = self.root / cats[-1].filename
        stack = contextlib.ExitStack()
        self.addCleanup(stack.close)
        stack.enter_context(patch.object(replay, "CATALOGUES", cats))
        digest = hashlib.sha256(expected_summary()).hexdigest()
        stack.enter_context(patch.object(replay, "SUMMARY_SHA256", digest))
        stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
        stack.enter_context(contextlib.redirect_stderr(io.StringIO()))

    def test_offline_replay_and_no_overwrite(self):
        with patch.object(replay, "urlopen") as request:
            replay.main(self.local)
            self.assertEqual(self.out.read_bytes(), expected_summary())
            self.out.write_bytes(b"keep")
            with self.assertRaises(SystemExit):
                replay.main(self.local)
            self.assertEqual(self.out.read_bytes(), b"keep")
            request.assert_not_called()

    def test_stream_without_seeking_or_unbounded_reads(self):
        class Stream(io.BytesIO):
            def read(self, size=-1):
                if size < 0:
                    raise AssertionError("unbounded read")
                return super().read(size)

            def seek(self, *args):
                raise AssertionError("not seekable")

        streams = [Stream((self.root / c.filename).read_bytes()) for c in replay.CATALOGUES]
        with patch.object(replay, "urlopen", side_effect=streams) as request:
            replay.main(["--download", "--out", str(self.out)])
        self.assertEqual([call.args[0] for call in request.call_args_list],
                         [replay.BASE + c.path for c in replay.CATALOGUES])
        self.assertEqual(self.out.read_bytes(), expected_summary())

    def test_changed_or_incomplete_last_archive_leaves_no_output(self):
        original = self.last.read_bytes()
        # Change only the gzip timestamp, preserving every decompressed byte.
        changed = original[:4] + b"\x01" + original[5:]
        self.assertEqual(gzip.decompress(changed), gzip.decompress(original))
        for data in (changed, original[:-4], b"not gzip"):
            self.last.write_bytes(data)
            error = io.StringIO()
            with contextlib.redirect_stderr(error), self.assertRaises(SystemExit):
                replay.main(self.local)
            self.assertIn(self.last.name, error.getvalue())
            if data == changed:
                self.assertIn("compressed SHA-256 mismatch", error.getvalue())
            self.assertFalse(self.out.exists())

    def test_wrong_reference_hash_leaves_no_output(self):
        with patch.object(replay, "SUMMARY_SHA256", "0" * 64), self.assertRaises(SystemExit):
            replay.main(self.local)
        self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()
