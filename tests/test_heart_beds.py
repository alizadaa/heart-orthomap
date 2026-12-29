import csv
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from scripts import heart_beds as hb


class BedInputs(unittest.TestCase):
    def test_aliases(self):
        with TemporaryDirectory() as tmp:
            sizes, names = Path(tmp) / "sizes", Path(tmp) / "names"
            sizes.write_text("chr4_GL000008v2_random\t4000\nchr1\t5000\n")
            names.write_text("chr4_GL000008v2_random\tGL000008.2\n")
            lengths, lookup = hb.read_contigs(sizes, names)
            self.assertEqual(lookup["chr1"], "chr1")
            cat = hb.SAME[0]
            header = hb.replay.HEADERS["human"]
            line = ["a", "GL000008.2", "247", "3877", "hg38", "mm10", "Epicardium"]
            line += [""] * (len(header) - 8) + ["Same mouse coarse cell type"]
            beds = {"Epicardium": io.StringIO()}
            for chrom, end, error in [("GL000008.2", "3877", None), ("missing", "3877", "unknown"),
                                      ("GL000008.2", "4001", "invalid BED")]:
                line[1], line[3] = chrom, end
                data = io.StringIO()
                csv.writer(data, delimiter="\t").writerows([header, line])
                data.seek(0)
                if error:
                    with self.assertRaisesRegex(ValueError, error):
                        hb.split_rows(data, cat, lengths, lookup, beds)
                else:
                    totals, audit = hb.split_rows(data, cat, lengths, lookup, beds)
                    self.assertEqual(totals["Epicardium"], 1)
                    self.assertEqual(audit[chrom]["rows"], 1)
                    self.assertEqual(beds["Epicardium"].getvalue(), "chr4_GL000008v2_random\t247\t3877\ta\n")
            names.write_text("chr4_GL000008v2_random\tGL000008.2\nchr1\tGL000008.2\n")
            with self.assertRaisesRegex(ValueError, "ambiguous"):
                hb.read_contigs(sizes, names)
