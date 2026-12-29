import hashlib
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from examples.rna_demo import make_inputs
from scripts.rna_panel import gene_map, run_panel


class PanelTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.manifest = self.root / "manifest.tsv"
        self.out = self.root / "result"
        rows = []
        for species in ("r", "s", "t"):
            genes = ["a", "b", "zero", "other"]
            mapping = "identity"
            if species != "r":
                mapping = species + ".tsv"
                (self.root / mapping).write_text(
                    "source_gene\treference_gene\nx\ta\ny\tb\nz\tzero\nunmeasured\tother\n")
                genes = ["x", "y", "z", "private"]
            obs = pd.DataFrame({"type": ["A", "A", "B", "B"], "integration_batch": species,
                                "barcode": "old"}, index=["1", "2", "3", "4"])
            if species == "r":
                obs["donor"] = ["d1", "d1", "d2", "d2"]
            x = np.array([[8, 1, 0, 91], [2, 1, 0, 97], [0, 1, 0, 99], [0, 1, 0, 99]])
            data = ad.AnnData(x, obs=obs, var=pd.DataFrame(index=genes))
            data.write_h5ad(self.root / f"{species}.h5ad")
            rows.append((species, f"{species}.h5ad", "r", "type", mapping, "X"))
        pd.DataFrame(rows, columns=["species", "counts_h5ad", "reference_species", "cell_type",
                                    "mapping", "counts_layer"]).to_csv(self.manifest, sep="\t", index=False)

    def test_native_before_intersection_and_raw_export(self):
        result = ad.read_h5ad(run_panel(self.manifest, self.out, 2))
        self.assertEqual(result.var_names.tolist(), ["a", "b", "zero"])
        self.assertEqual(result.obs_names.tolist(), [f"{s}:{b}" for s in "rst" for b in "1234"])
        self.assertEqual(result.obs.barcode.tolist(), list("1234") * 3)
        self.assertTrue(result.obs.native_barcode.eq("old").all())
        self.assertTrue(result.obs.donor.iloc[4:].isna().all())
        self.assertTrue(result.obs.native_library_size.eq(100).all())
        np.testing.assert_array_equal(result.X.toarray()[:4], [[8, 1, 0], [2, 1, 0], [0, 1, 0], [0, 1, 0]])
        prof = pd.read_csv(self.out / "native_profiles.tsv.gz", sep="\t")
        a = prof.query("species == 's' and cell_type == 'A'").set_index("source_gene")
        self.assertTrue(pd.isna(a.loc["private", "reference_gene"]))
        self.assertAlmostEqual(a.loc["x", "mean_log1p_cp10k"], np.log1p([800, 200]).mean())
        self.assertEqual(a.loc["x", "detection"], 1)
        self.assertEqual(a.loc["x", "rest_detection"], 0)
        self.assertEqual(a.loc["x", "rest_mean_log1p_cp10k"], 0)
        self.assertFalse(a.loc["y", "enriched"])  # Detected everywhere, not specific.
        shared = pd.read_csv(self.out / "shared_signal.tsv.gz", sep="\t")
        self.assertEqual(shared.query("shared_enriched")[["cell_type", "reference_gene"]].values.tolist(),
                         [["A", "a"]])

    def test_missing_and_underpowered_are_not_negative(self):
        for labels in (["A"] * 4, ["A"] * 3 + ["B"]):
            path = self.root / "t.h5ad"
            data = ad.read_h5ad(path)
            data.obs["type"] = labels
            data.write_h5ad(path)
            out = self.root / str(labels.count("A"))
            run_panel(self.manifest, out, 2)
            shared = pd.read_csv(out / "shared_signal.tsv.gz", sep="\t")
            self.assertTrue(shared.n_evaluable.eq(2).all())
            self.assertTrue(shared.shared_enriched.isna().all())
            support = pd.read_csv(out / "support.tsv", sep="\t")
            self.assertEqual(support.query("species == 't' and cell_type == 'B'").n_cells.item(),
                             labels.count("B"))
            native = pd.read_csv(out / "native_profiles.tsv.gz", sep="\t").query("species == 't'")
            self.assertTrue(native.enriched.isna().all())
            if "B" not in labels:
                self.assertFalse(native.cell_type.eq("B").any())
                self.assertTrue(native.rest_detection.isna().all())

    def test_one_species_disagrees(self):
        path = self.root / "s.h5ad"
        data = ad.read_h5ad(path)
        data.obs["type"] = ["B", "B", "A", "A"]
        data.write_h5ad(path)
        run_panel(self.manifest, self.out, 2)
        shared = pd.read_csv(self.out / "shared_signal.tsv.gz", sep="\t")
        row = shared.query("cell_type == 'A' and reference_gene == 'a'").iloc[0]
        self.assertEqual(row.n_enriched, 2)
        self.assertFalse(row.shared_enriched)

    def test_ambiguous_maps_rejected_before_matching(self):
        path = self.root / "s.tsv"
        original = path.read_text()
        for extra in ("x\tnew", "absent\ta", "x\ta"):
            path.write_text(original + extra + "\n")
            with self.assertRaisesRegex(ValueError, "1:1"):
                run_panel(self.manifest, self.out)

    def test_two_species_crosswalk_qc_and_receipt(self):
        rows = pd.read_csv(self.manifest, sep="\t")
        rows.iloc[:2].to_csv(self.manifest, sep="\t", index=False)
        labels = self.root / "types.tsv"
        labels.write_text("species\tsource_cell_type\tcell_type\nr\tA\talpha\nr\tB\tbeta\n"
                          "s\tA\talpha\ns\tB\tbeta\n")
        result = ad.read_h5ad(run_panel(self.manifest, self.out, 2, labels))
        self.assertEqual(result.obs.cell_type.tolist(), ["alpha", "alpha", "beta", "beta"] * 2)
        self.assertEqual(result.obs.type.tolist(), ["A", "A", "B", "B"] * 2)
        qc = pd.read_csv(self.out / "species_qc.tsv", sep="\t")
        np.testing.assert_allclose(qc.median_retained_fraction, [0.02, 0.02])
        receipt = json.loads((self.out / "receipt.json").read_text())

        def sha(path):
            return hashlib.sha256(path.read_bytes()).hexdigest()

        self.assertEqual(receipt["input_sha256"], {
            "manifest": sha(self.manifest), "label_crosswalk": sha(labels),
            "species": {"r": {"counts_h5ad": sha(self.root / "r.h5ad")},
                        "s": {"counts_h5ad": sha(self.root / "s.h5ad"),
                              "mapping": sha(self.root / "s.tsv")}}})
        self.assertEqual(receipt["output_sha256"], {
            p.name: sha(p) for p in self.out.iterdir() if p.name != "receipt.json"})
        labels.write_text("species\tsource_cell_type\tcell_type\nr\tA\talpha\n")
        with self.assertRaisesRegex(ValueError, "Missing crosswalk"):
            run_panel(self.manifest, self.root / "missing", 2, labels)
        labels.write_text(labels.read_text() + "r\tA\tbeta\n")
        with self.assertRaisesRegex(ValueError, "one row"):
            run_panel(self.manifest, self.root / "ambiguous", 2, labels)

    def test_reject_single_species_and_mixed_feature_input(self):
        rows = pd.read_csv(self.manifest, sep="\t")
        single = self.root / "single.tsv"
        rows.iloc[:1].to_csv(single, sep="\t", index=False)
        with self.assertRaisesRegex(ValueError, "at least 2"):
            run_panel(single, self.out)
        path = self.root / "s.h5ad"
        data = ad.read_h5ad(path)
        data.var["feature_types"] = ["Gene Expression"] * 3 + ["Peaks"]
        data.write_h5ad(path)
        with self.assertRaisesRegex(ValueError, "RNA-only"):
            run_panel(self.manifest, self.out)

    def test_invalid_counts_and_minimum(self):
        with self.assertRaisesRegex(ValueError, "min_cells"):
            run_panel(self.manifest, self.out, 0)
        path = self.root / "s.h5ad"
        data = ad.read_h5ad(path)
        data.X = data.X.astype(float)
        data.X[0, 0] = 1.5
        data.write_h5ad(path)
        with self.assertRaisesRegex(ValueError, "raw integer"):
            run_panel(self.manifest, self.out)
        data.X[0] = 0
        data.write_h5ad(path)
        with self.assertRaisesRegex(ValueError, "positive native"):
            run_panel(self.manifest, self.out)

    def test_bundled_maps(self):
        from heart_orthomap import load_bundled_mapping
        from unittest.mock import patch

        for species in ("mouse", "zebrafish"):
            table = load_bundled_mapping(species)
            edges = table.edges
            single = edges[edges.human_perspective_type.eq("One2One")].iloc[0]
            ambiguous = edges[edges.human_perspective_type.ne("One2One")].iloc[0]
            row = SimpleNamespace(species=species, reference_species="human", mapping="bundled")
            with patch("scripts.rna_panel.load_bundled_mapping", return_value=table):
                mapped, digest = gene_map(row, self.root, pd.Index([single.source_id, ambiguous.source_id]))
            self.assertEqual(digest, table.provenance["mapping_sha256"])
            self.assertEqual(mapped.iloc[0], single.target_id)
            self.assertTrue(pd.isna(mapped.iloc[1]))

    def test_both_demo_panels(self):
        root = self.root / "demo"
        make_inputs(root)
        rows = pd.read_csv(root / "panel5.tsv", sep="\t")
        rows.iloc[:4].to_csv(root / "panel4.tsv", sep="\t", index=False)
        for n, features in [(3, 544), (4, 544), (5, 512)]:
            result = ad.read_h5ad(run_panel(root / f"panel{n}.tsv", root / str(n), 20))
            self.assertEqual(result.shape, (300 * n, features))
            self.assertTrue(result.obs_names.is_unique)
            self.assertTrue(sparse.issparse(result.X))
            self.assertEqual((result.X != result.layers["counts"]).nnz, 0)
            for species in result.obs.species.unique():
                block = result[result.obs.species == species]
                native = ad.read_h5ad(root / f"{species}.h5ad")
                counts = native.layers.get("counts", native.X)
                idx = native.var_names.get_indexer(block.var[f"{species}:source_gene"])
                self.assertTrue((idx >= 0).all())
                self.assertEqual((counts[:, idx] != block.X).nnz, 0)
                self.assertGreaterEqual((np.ptp(block.X.toarray(), axis=0) > 0).sum(), 200)
                np.testing.assert_array_equal(block.obs.native_library_size, counts.sum(axis=1).A1)
                np.testing.assert_array_equal(block.obs.integration_batch, native.obs.integration_batch)
                np.testing.assert_array_equal(block.obs.barcode, native.obs_names)
