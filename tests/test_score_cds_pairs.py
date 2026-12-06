import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import pandas as pd
import anndata as ad
import numpy as np
from scipy import sparse

from heart_orthomap import MappingTable, convert_anndata, load_bundled_mapping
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
                ids = pd.Index(audit.source_id.unique())
                data = ad.AnnData(sparse.csr_matrix(np.ones((1, len(ids)), dtype=np.int64)),
                                 obs=pd.DataFrame(index=["fixture"]), var=pd.DataFrame(index=ids))
                result = convert_anndata(data, load_bundled_mapping(species), strategy="best_nucleotide",
                                         counts_layer=None, source_ambiguity="drop", tie_policy="drop",
                                         nucleotide_scores=scores, nucleotide_provenance="test verified CDS inputs")
                self.assertEqual(result.adata.n_vars, unique_targets + 1)  # Includes MYH6 singleton control.
                self.assertEqual(result.adata.var_names.intersection(["ENSG00000197616"]).size, 1)
                self.assertEqual(result.adata.X.sum(), unique_targets + 1)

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
