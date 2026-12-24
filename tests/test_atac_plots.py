import csv
import importlib.util
from pathlib import Path
import tempfile
import unittest
from xml.etree import ElementTree

from heart_orthomap import atac_plots


def _rows(panel="human,mouse", scope="same", cell="Epicardium", counts=(300, 200, 0, 0)):
    categories = list(range(1, len(counts) - 1)) + ["no_alignment", "unresolved"]
    return [[panel.split(",")[0], scope, cell, panel, str(b), c, sum(counts), c / sum(counts)]
            for b, c in zip(categories, counts)]


def _labels(path):
    return [node.text for node in ElementTree.parse(path).iter("{http://www.w3.org/2000/svg}text")]


@unittest.skipUnless(importlib.util.find_spec("matplotlib"), "Optional plots extra is not installed")
class AtacPlots(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.summary = Path(tmp.name) / "summary.tsv"
        self.out = Path(tmp.name) / "figures"

    def render(self, rows, out=None):
        with self.summary.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow("source scope cell_type panel breadth count total fraction".split())
            writer.writerows(rows)
        return atac_plots.plot_atac(self.summary, out or self.out)

    def test_data_labels_reproducibility_and_no_overwrite(self):
        rows = _rows() + _rows(cell="Glia", counts=(0, 9999, 1, 0))
        self.assertIsNone(self.render(rows))
        expected = {f"atac_human_same_{kind}.{ext}"
                    for kind in ("stacked", "donuts") for ext in ("svg", "png")}
        self.assertEqual({p.name for p in self.out.iterdir()}, expected)
        bars = _labels(self.out / "atac_human_same_stacked.svg")
        self.assertLess(bars.index("Glia"), bars.index("Epicardium"))
        for label in ("Peak count", "Proportion of source peaks", "10,000", "100%"):
            self.assertIn(label, bars)
        donuts = _labels(self.out / "atac_human_same_donuts.svg")
        for label in ("No alignment", "Unresolved", "0%", "<0.1%", "200", "40.0%"):
            self.assertIn(label, donuts)
        with self.assertRaises(FileExistsError):
            self.render(rows)
        second = self.out.with_name("reordered")
        self.render(reversed(rows), second)
        for name in expected:
            data = (self.out / name).read_bytes()
            if name.endswith(".png"):
                self.assertTrue(data.startswith(b"\x89PNG"))
            self.assertEqual(data, (second / name).read_bytes())

    def test_distinct_sources_scopes_and_panels(self):
        self.render(_rows() + _rows("mouse,human", "any", "Atria") +
                    _rows("human,mouse,chicken,pig,zebrafish", "same", "Glia",
                          (1, 2, 3, 4, 5, 6, 7)) + _rows(scope="any", cell="Endocardium"))
        self.assertEqual(len(list(self.out.iterdir())), 16)
        for stem, cell, scope in [
                ("human_same", "Epicardium", "Same"),
                ("human_same_panel2", "Glia", "Same"),
                ("mouse_any", "Atria", "Any"),
                ("human_any", "Endocardium", "Any")]:
            for kind in ("stacked", "donuts"):
                labels = _labels(self.out / f"atac_{stem}_{kind}.svg")
                self.assertIn(cell, labels)
                self.assertTrue(any(label.startswith(scope + " cell type") for label in labels))
                self.assertEqual("5 species" in labels, cell == "Glia")

    def test_invalid_data_does_not_create_directory(self):
        for column, value in [(0, "mouse"), (1, "other"), (2, " "), (3, "human"),
                              (3, "human,human"), (3, "human,Mouse"), (4, "3"),
                              (5, -1), (5, 3.5), (6, 0), (7, .63), (7, "nan"), (7, "inf")]:
            with self.subTest(column=column, value=value), self.assertRaises(ValueError):
                rows = _rows()
                rows[0][column] = value
                self.render(rows)
        wrong_total = _rows()
        wrong_total[-1][6] = 501  # Zero fraction is valid but denominator differs.
        incomplete = _rows()
        incomplete[0][5:] = [250, 500, .5]
        for rows in ([], _rows()[:-1], _rows() + _rows(), wrong_total, incomplete):
            with self.assertRaises(ValueError):
                self.render(rows)
        self.assertFalse(self.out.exists())

    def test_printed_text_extents_for_long_names_and_large_panel(self):
        from matplotlib import rc_context

        panel = ("human",) + tuple(f"species_{i}" for i in range(13))
        colors = atac_plots._palette(len(panel))
        self.assertEqual(len(set(colors)), len(panel) + 2)
        self.assertEqual(colors[-2:], atac_plots._palette(2)[-2:])
        names = ["Early ventricular cardiomyocytes (proliferating) " * 2,
                 "LongUnbrokenIdentifier" * 5, "Epicardium", "Cells $A$ & $B$"]
        counts = [1000000] * len(colors)
        records = [(name, counts, sum(counts)) for name in names]
        for chart in (atac_plots._stacked, atac_plots._donuts):
            with self.subTest(chart=chart.__name__), rc_context({"font.family": "DejaVu Sans"}):
                fig = chart(("human", "same", panel), records, colors)
                fig.set_dpi(180)
                fig.canvas.draw()
                seen = []
                for text in fig.axes[0].texts:
                    box = text.get_window_extent()
                    self.assertTrue(fig.bbox.contains(box.x0, box.y0), text.get_text())
                    self.assertTrue(fig.bbox.contains(box.x1, box.y1), text.get_text())
                    for other, label in seen:
                        self.assertFalse(box.overlaps(other), (text.get_text(), label))
                    seen.append((box, text.get_text()))
                fig.clear()


if __name__ == "__main__":
    unittest.main()
