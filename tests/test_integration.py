import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scripts.integrate_panel import select
from scripts.panel_maps import check
from pathlib import Path


class PanelInputs(unittest.TestCase):
    def setUp(self):
        x = np.random.default_rng(7).poisson(2, (120, 200))
        labels = np.repeat(["a", "b"], 60)
        self.panel = ad.AnnData(sparse.csr_matrix(x), obs=pd.DataFrame({
            "species": labels, "batch": labels, "native_library_size": x.sum(axis=1) + 50
        }, index=[str(i) for i in range(len(x))]))

    def test_maps(self):
        check(Path(__file__).resolve().parents[1] / "examples/maps")

    def test_counts_and_hvgs(self):
        x, positions, meta = select(self.panel, "batch", 100)
        self.assertEqual(x.shape, (120, 100))
        self.assertTrue((np.diff(positions) > 0).all())
        np.testing.assert_array_equal(meta.native, self.panel.obs.native_library_size)
        self.panel.obs["native_library_size"] = 1
        with self.assertRaisesRegex(ValueError, "raw X"):
            select(self.panel, "batch", 100)

    def test_batch_validation(self):
        with self.assertRaisesRegex(ValueError, "Missing obs"):
            select(self.panel, "study", 100)
        self.panel.obs["batch"] = "one"
        with self.assertRaisesRegex(ValueError, "species-specific"):
            select(self.panel, "batch", 100)
        with self.assertRaisesRegex(ValueError, "50 cells"):
            select(self.panel[:80], "species", 100)
