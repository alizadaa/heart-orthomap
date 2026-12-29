import csv
import gzip
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from heart_orthomap.atac import run_atac, digest
from heart_orthomap.cli import main
from heart_orthomap.epo import convert as convert_responses, main as convert
from heart_orthomap.peak_alignment import Block, Index, Placement, metrics, project


class Comparisons(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        shutil.copytree(Path(__file__).resolve().parents[1] / "examples/atac", self.root, dirs_exist_ok=True)
        self.out = self.root / "results"
        self.plan = json.loads((self.root / "plan.json").read_text())

    def execute(self):
        path = self.root / "test.json"
        path.write_text(json.dumps(self.plan))
        return run_atac(path, self.out)

    def table(self, name):
        with gzip.open(self.out / f"{name}.tsv.gz", "rt") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def test_three_species_demo(self):
        main(["atac", "--config", str(self.root / "plan.json"), "--out", str(self.out)])
        self.assertEqual(len(self.table("master")), 11)
        summary = json.loads((self.out / "report.json").read_text())
        for name, sha in summary["outputs_sha256"].items():
            self.assertEqual(digest(self.out / name), sha)
        with (self.out / "summary.tsv").open() as stream:
            totals = [int(r["count"]) for r in csv.DictReader(stream, delimiter="\t")]
        self.assertEqual(totals, [1, 2, 1, 1, 1, 2, 1, 1, 1, 1])  # any, same
        by_peak = {r["peak_id"]: r for r in self.table("breadth") if r["scope"] == "same"}
        self.assertEqual(by_peak["human:H:10-50"]["supported_species"], "human,mouse,third")
        self.assertEqual(by_peak["human:H:100-140"]["breadth"], "2")  # two mouse partners
        self.assertEqual(by_peak["human:H:480-490"]["breadth"], "unresolved")
        self.assertEqual(by_peak["human:H:700-740"]["breadth"], "no_alignment")
        with self.assertRaises(FileExistsError):
            self.execute()

    def test_both_origins_duplicates_and_missing_groups(self):
        self.plan.pop("origins")
        self.plan["species"].pop("third")
        self.plan["maps"].pop()
        self.plan["species"]["human"]["samples"].append(
            dict(id="later", cell_type="Epicardium", stage="later", bed="human.bed"))
        self.execute()
        self.assertEqual(len(self.table("calls")), 16)
        self.assertEqual(len(self.table("master")), 10)
        states = {(r["peak_id"], r["scope"]): r["status"] for r in self.table("evidence")}
        self.assertEqual(states["mouse:M:320-360", "same"], "missing_cell_type")
        self.assertEqual(states["mouse:M:320-360", "any"], "supported")
        self.assertEqual(states["human:H:310-350", "same"], "aligned_no_hit")

    def test_reverse_only_and_nonmatching_bases(self):
        (self.root / "hm.chain").write_text("chain 9 H 1000 + 0 600 M 1000 + 30 630 1\n600\n")
        self.execute()
        first = next(r for r in self.table("pairs") if r["partner_id"] == "mouse:M:20-60")
        self.assertEqual([first[k] for k in ("forward_bp", "reverse_bp", "reciprocal_bp")],
                         ["20", "40", "0"])
        self.assertEqual(self.table("evidence")[0]["status"], "nonreciprocal")

    def test_gap_not_span(self):
        (self.root / "hm.chain").write_text(
            "chain 8 H 1000 + 0 600 M 1000 + 10 610 4\n15 30 30\n555\n")
        self.execute()
        self.assertEqual(self.table("evidence")[0]["aligned_bp"], "10")
        self.assertEqual(self.table("evidence")[0]["status"], "nonreciprocal")

    def test_tied_reverse_only_cannot_create_source_specific_call(self):
        (self.root / "hm.chain").write_text("chain 9 H 1000 + 0 600 M 1000 + 60 660 1\n600\n")
        (self.root / "mh.chain").write_text(
            "chain 9 M 1000 + 20 60 H 1000 + 10 50 2\n40\n"
            "chain 9 M 1000 + 20 60 H 1000 + 15 55 3\n40\n")
        self.execute()
        self.assertEqual(self.table("evidence")[0]["status"], "ambiguous_reverse")
        self.assertEqual(self.table("breadth")[0]["breadth"], "unresolved")
        pair = self.table("pairs")[0]
        self.assertEqual([pair[k] for k in ("forward_bp","reverse_bp","reciprocal_bp",
                                           "ambiguous_reverse_bp","pass")], ["0","0","0","40","0"])

    def test_tied_placements_do_not_pool_subthreshold_evidence(self):
        y = ("Y", 0, 12)
        p = project([y], [("a", 9, Block(y, ("X", 0, 12), "+")),
                          ("b", 9, Block(y, ("X", 20, 32), "-"))])[y]
        self.assertEqual(p.possible_reverse_bp(("X", 0, 32)), 12)
        self.assertEqual(p.possible_reverse_bp(("Z", 0, 32)), 0)

    def test_supported_partner_outweighs_reverse_ambiguity(self):
        (self.root / "mh.chain").write_text(
            "chain 9 M 1000 + 20 60 H 1000 + 10 50 1\n40\n"
            "chain 9 M 1000 + 110 150 H 1000 + 10 50 2\n40\n"
            "chain 9 M 1000 + 110 150 H 1000 + 15 55 3\n40\n")
        self.execute()
        first = self.table("evidence")[0]
        self.assertEqual(first["status"], "supported")
        self.assertEqual(json.loads(first["partner_ids"]), ["mouse:M:20-60"])

    def test_missing_map_reports_lower_bound(self):
        self.plan["maps"].pop()
        self.execute()
        first = self.table("breadth")[0]
        self.assertEqual((first["breadth"], first["minimum_supported"]), ("unresolved", "2"))

    def test_bad_inputs_have_no_success_marker(self):
        for i, (name, text) in enumerate([
                ("human.sizes", "H\t999\n"), ("human.bed", "H\t-1\t100\n"),
                ("human.bed", ""), ("hm.chain", "chain 1 H 1000 + 0 4 M 1000 + 0 4 1\n3\n")]):
            path = self.root / name
            before = path.read_text()
            path.write_text(text)
            self.out = self.root / str(i)
            with self.assertRaises(ValueError):
                self.execute()
            self.assertFalse((self.out / "report.json").exists())
            path.write_text(before)

    def test_epo_end_to_end(self):
        convert(["--input", str(self.root / "epo.json"), "--query", "H", "10", "50",
                 "--source-species", "toy_human", "--target-species", "toy_mouse",
                 "--source-assembly", "toyH", "--target-assembly", "toyM",
                 "--out", str(self.root / "runs.tsv"), "--coverage-out", str(self.root / "queries.bed")])
        run_atac(self.root / "epo-plan.json", self.out)
        self.assertEqual([r["status"] for r in self.table("evidence")],
                         ["supported"] * 2 + ["missing_query"] * 10)
        self.assertEqual(self.table("pairs")[0]["reciprocal_bp"], "")

    def test_epo_rejects_inconsistent_coverage(self):
        header = "source_chrom\tsource_start\tsource_end\ttarget_chrom\ttarget_start\ttarget_end\tstrand\tmap_id\n"
        run = "H\t10\t50\tM\t20\t60\t+\ta\n"
        for i, (runs, coverage) in enumerate([("", "H\t10\t50\n"),
                                             (run, "H\t10\t50\nH\t210\t250\n"),
                                             (run, "H\t12\t50\n")]):
            (self.root / "runs.tsv").write_text(header + runs)
            (self.root / "queries.bed").write_text(coverage)
            out = self.root / f"inconsistent_{i}"
            with self.assertRaisesRegex(ValueError, "EPO"):
                run_atac(self.root / "epo-plan.json", out)
            self.assertFalse((out / "report.json").exists())

    def test_epo_overlap_preserves_gaps_and_within_response_ambiguity(self):
        data = json.loads((self.root / "epo.json").read_text())
        source, target = data[0]["alignments"]
        source.update(end=25, seq="A" * 15)
        peak = ("H", 10, 20)
        for strand in (1, -1):
            target.update(end=30, strand=strand, seq="AAAAA-----AAAAA")
            for ambiguous in (False, True):
                records = [source, target]
                if ambiguous:
                    records.append(dict(target, start=22, end=31))
                rows = [(q, [{"alignments": records}]) for q in (peak, ("H", 13, 25))]
                result = convert_responses(rows, source_species="toy_human", target_species="toy_mouse",
                                           source_assembly="toyH", target_assembly="toyM")
                stream = [(r.map_id, 0, Block(r[:3], r[3:6], r.strand)) for r in result.runs]
                p = project([peak], stream, Index(result.coverage))[peak]
                self.assertEqual((p.status, p.bp), ("ambiguous", 0) if ambiguous else ("mapped", 5))

    def test_opposite_strands_and_ambiguity(self):
        x, y = ("X", 0, 50), ("Y", 10, 60)
        f, g = Block(x, y, "-"), Block(x, y, "+")
        left = Placement("mapped", (f,))
        for block, n in [(f, 50), (g, 0)]:
            right = Placement("mapped", (block.flip(),))
            self.assertEqual(metrics(x, y, left, right), (50, 50, n))
        p = project([x], [("a", 9, f), ("b", 9, g)])
        self.assertEqual(p[x].status, "ambiguous")
        p = project([x], [("a", 9, f), ("b", 10, g)])
        self.assertEqual(p[x].blocks, (g,))
