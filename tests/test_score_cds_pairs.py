import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pandas as pd
import anndata as ad
import numpy as np
from scipy import sparse

from heart_orthomap import MappingTable, convert_anndata, load_bundled_mapping
from heart_orthomap.cli import main as convert_cli
from heart_orthomap.mapping import file_sha256

if importlib.util.find_spec("Bio") is not None:
    path = Path(__file__).resolve().parents[1] / "scripts" / "score_cds_pairs.py"
    spec = importlib.util.spec_from_file_location("score_cds_pairs", path)
    scorer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(scorer)
else:
    scorer = None


@unittest.skipIf(scorer is None, "Install biopython==1.86 to test CDS scoring")
class CDSScorerTests(unittest.TestCase):
    def test_released_scores_round_trip_through_actual_converter(self):
        root = Path(__file__).resolve().parents[1]
        for species, score_count, unique_targets in (("mouse", 1521, 353), ("zebrafish", 6250, 2818)):
            with self.subTest(species=species):
                folder = root / "docs" / "nucleotide_ensembl116" / species
                receipt = json.loads((folder / "receipt.json").read_text())
                self.assertEqual(receipt["scorer_sha256"], file_sha256(root / "scripts/score_cds_pairs.py"))
                for name, pin in receipt["output_sha256"].items():
                    self.assertEqual(file_sha256(folder / name), pin)
                audit = pd.read_csv(folder / "cds_pair_audit.tsv.gz", sep="\t")
                scores = pd.read_csv(folder / "cds_scores.tsv.gz", sep="\t")
                self.assertEqual(len(scores), score_count)
                mapping = load_bundled_mapping(species)
                self.assertEqual(receipt["mapping"], mapping.provenance)
                self.assertEqual(audit.status.value_counts().to_dict(), receipt["pair_status_counts"])
                scored = audit.loc[audit.status.eq("scored")].reset_index(drop=True)
                pd.testing.assert_frame_equal(scores, scored[list(scorer.SCORE_KEYS)])
                np.testing.assert_allclose(scored.nucleotide_score, 100 * scored.identical_bases /
                                           scored[["source_cds_bases", "target_cds_bases"]].max(axis=1))
                ids = pd.Index(audit.source_id.unique())
                data = ad.AnnData(sparse.csr_matrix(np.ones((1, len(ids)), dtype=np.int64)),
                                 obs=pd.DataFrame(index=["fixture"]), var=pd.DataFrame(index=ids))
                result = convert_anndata(data, mapping, strategy="best_nucleotide",
                                         counts_layer=None, source_ambiguity="drop", tie_policy="drop",
                                         nucleotide_scores=scores, nucleotide_provenance="test verified CDS inputs")
                self.assertEqual(result.adata.n_vars, unique_targets + 1)  # Includes MYH6 singleton control.
                self.assertEqual(result.adata.var_names.intersection(["ENSG00000197616"]).size, 1)
                self.assertEqual(result.adata.X.sum(), unique_targets + 1)

    def test_cli_scoring_comparison_and_h5ad(self):
        scripts = Path(scorer.__file__).parent
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            mapping, source, human = (root / name for name in ("map.tsv", "mouse.fa", "human.fa"))
            mapping.write_text("source_id\ttarget_id\tsource_symbol\ttarget_symbol\tsequence_score\n"
                               "ENSMUSG1\tENSG1\tM1\tH1\t70\nENSMUSG2\tENSG1\tM2\tH1\t90\n")
            source.write_text(">ENSMUST1.1 cds chromosome:GRCm39:1:1:6:1 gene:ENSMUSG1\nAAAGGG\n"
                              ">ENSMUST2.1 cds chromosome:GRCm39:1:1:6:1 gene:ENSMUSG2\nAAACCC\n")
            human.write_text(">ENST1.1 cds chromosome:GRCh38:1:1:6:1 gene:ENSG1\nAAAGGG\n")
            common = ["--species", "mouse", "--mapping", str(mapping)]

            def run(script, *args):
                return subprocess.run([sys.executable, str(scripts / script), *common, *args],
                                      capture_output=True, text=True, check=False)

            for workers in (1, 2):
                result = run("score_cds_pairs.py", "--source-cds", str(source), "--human-cds", str(human),
                             "--ensembl-release", "116", "--workers", str(workers), "--out", str(root / str(workers)))
                self.assertEqual(result.returncode, 0, result.stderr)
            read_receipt = lambda workers: json.loads((root / str(workers) / "receipt.json").read_text())
            self.assertEqual(read_receipt(1), read_receipt(2))
            result = run("compare_cds_to_ensembl.py", "--audit-dir", str(root / "2"),
                         "--out", str(root / "comparison"))
            self.assertEqual(result.returncode, 0, result.stderr)
            summary = json.loads((root / "comparison" / "comparison.json").read_text())
            self.assertEqual(summary["comparison"], {"different": 1})
            data = ad.AnnData(sparse.csr_matrix([[7, 11]]), obs=pd.DataFrame(index=["cell"]),
                             var=pd.DataFrame(index=["ENSMUSG1", "ENSMUSG2"]))
            data.write_h5ad(root / "input.h5ad")
            convert_cli(["convert", *common, "--input", str(root / "input.h5ad"), "--counts-layer", "X",
                         "--strategy", "best_nucleotide", "--nucleotide-scores", str(root / "2/cds_scores.tsv.gz"),
                         "--nucleotide-provenance", "synthetic test fixture", "--out", str(root / "mapped")])
            saved = ad.read_h5ad(root / "mapped/human_mapped.h5ad")
            self.assertEqual(saved.var_names.tolist(), ["ENSG1"])
            np.testing.assert_array_equal(saved.layers["counts"].toarray(), [[7]])

    def test_cds_choice_namespace_and_missing(self):
        def record(tx, gene, seq, assembly="GRCh38"):
            return f">{tx} cds chromosome:{assembly}:1:1:12:1 gene:{gene}\n{seq}\n"

        with tempfile.TemporaryDirectory() as tmp:
            ref = Path(tmp) / "ref.fa"
            ref.write_text(record("ENST2.1", "ENSG1.9", "ACGTAC") +
                           record("ENST1.1", "ENSG1.9", "CCCGGG") +
                           record("ENST3.1", "ENSG1.9", "NNNTACAAA") +
                           record("ENST4.2", "ENSG2.1", "ACGT"))
            found, rejected = scorer.select_cds(ref, "human", {"ENSG1", "ENSG2", "ENSG3"})
            self.assertEqual(found, {"ENSG1": ("ENST1.1", "CCCGGG")})
            self.assertEqual(rejected, {"ENSG2"})
            ref.write_text(record("ENST1.1", "ENSG1.9", "CCCGGG", "GRCh37"))
            with self.assertRaisesRegex(ValueError, "GRCh38"):
                scorer.select_cds(ref, "human", {"ENSG1"})

    def test_global_alignment_coverage_and_limit(self):
        left, right = ("left", "AAACCCGGG"), ("right", "AAAGGG")
        result = scorer.align_pair((left, right, {}, 1000))
        self.assertEqual(result["nucleotide_identity_pct"], 100)
        self.assertAlmostEqual(result["source_aligned_fraction"], 2 / 3)
        self.assertEqual(result["target_aligned_fraction"], 1)
        self.assertAlmostEqual(result["nucleotide_score"], 100 * 2 / 3)
        self.assertEqual(scorer.align_pair((left, right, {}, 20))["status"], "alignment_size_limit")

    def test_alignment_ties_admit_one_metric_and_are_symmetric(self):
        left, right = ("left", "AAAAAC"), ("right", "AACCCA")
        for first, second in [(left, right), (right, left)]:
            result = scorer.align_pair((first, second, {}, 1000))
            self.assertEqual((result["identical_bases"], result["aligned_bases"]), (3, 3))
            self.assertEqual(result["nucleotide_score"], 50)

    def test_long_optimal_path_ties_remain_detectable(self):
        left = ("left", "C" * 2115 + "AAA" + "G" * 6)
        right = ("right", "C" * 2115 + "AAAAAA" + "G" * 6)
        self.assertTrue(scorer.align_pair((left, right, {}, 10_000_000))["tied_after_alignment_tiebreaks"])

    def test_only_exclusive_competitors_and_explicit_controls(self):
        table = MappingTable(pd.DataFrame([
            ("ENSMUSG1", "ENSG1", "M1", "H1"), ("ENSMUSG2", "ENSG1", "M2", "H1"),
            ("ENSMUSG3", "ENSG1", "M3", "H1"), ("ENSMUSG3", "ENSG2", "M3", "H2"),
            ("ENSMUSG4", "ENSG3", "M4", "H3"),
        ], columns=["source_id", "target_id", "source_symbol", "target_symbol"]), "mouse")
        edges, n = scorer.scope(table, ["ENSG3"])
        self.assertEqual(n, 2)
        self.assertEqual(set(edges.source_id), {"ENSMUSG1", "ENSMUSG2", "ENSMUSG4"})
        with self.assertRaisesRegex(ValueError, "exclusive"):
            scorer.scope(table, ["ENSG2"])
        table.edges["source_id"] += ".1"
        with self.assertRaisesRegex(ValueError, "unversioned native"):
            scorer.scope(table, [])

    def test_gzip_exact_reproducibility(self):
        with tempfile.TemporaryDirectory() as tmp:
            left, right = (Path(tmp) / key for key in ("a.gz", "b.gz"))
            for path in (left, right):
                scorer.write_table(path, ["a"], [{"a": "test"}])
            self.assertEqual(left.read_bytes(), right.read_bytes())
