"""The bin count check must accept a complete run and catch the ways bins were lost in 2.0.2."""
import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_bin_counts  # noqa: E402

BINS = ["MEGAHIT-VAMB-s1.1", "MEGAHIT-VAMB-s1.10", "MEGAHIT-MetaBAT2-s1.1", "MEGAHIT-BinetteRefined-s1_bin1"]


class CheckBinCountsTest(unittest.TestCase):
    def run_check(self, checkm=BINS, tiara=BINS, genes=None, require=frozenset()):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            for name in BINS:
                binner = name.split("-")[1].replace("Refined", "")
                folder = out / "Binning" / binner / "bins"
                folder.mkdir(parents=True, exist_ok=True)
                (folder / (name + ".fa.gz")).touch()
            for path, header, names in [
                ("Binning/QC/CheckM/x_qa.txt", "Bin Id", checkm),
                ("Binning/Tiara/tiara_summary.tsv", "BinID", tiara),
            ]:
                (out / path).parent.mkdir(parents=True, exist_ok=True)
                (out / path).write_text("\n".join([f"{header}\tx", *(f"{name}\t1" for name in names)]) + "\n")
            if genes is not None:
                folder = out / "Binning/QC/GUNC/raw/x"
                folder.mkdir(parents=True)
                rows = [f"{name}\t{genes if name == BINS[0] else 900}" for name in BINS]
                (folder / "GUNC.x.maxCSS_level.tsv").write_text("\n".join(["genome\tn_genes_called", *rows]) + "\n")
            text = io.StringIO()
            with contextlib.redirect_stdout(text), contextlib.redirect_stderr(text):
                code = check_bin_counts.check(out, [], set(require))
            return code, text.getvalue()

    def test_complete(self):
        code, text = self.run_check()
        self.assertEqual(code, 0, text)
        self.assertIn("MEGAHIT-VAMB-s1\t2\t2\t2", text)

    def test_missing_bin_set(self):
        code, text = self.run_check(checkm=BINS[2:])
        self.assertEqual(code, 1)
        self.assertIn("checkm: missing: MEGAHIT-VAMB-s1.10", text)

    def test_bin_without_genes(self):
        self.assertEqual(self.run_check(checkm=BINS[1:], genes=0)[0], 0)
        self.assertEqual(self.run_check(checkm=BINS[1:], genes=12)[0], 1)
        self.assertEqual(self.run_check(tiara=BINS[1:], genes=0)[0], 1)  # only CheckM/CheckM2 may skip it

    def test_same_count_other_name(self):
        code, text = self.run_check(tiara=["MEGAHIT-VAMB-s1", *BINS[1:]])
        self.assertEqual(code, 1)
        self.assertIn("tiara: unknown bin: MEGAHIT-VAMB-s1\n", text)

    def test_duplicate_row(self):
        self.assertEqual(self.run_check(tiara=[*BINS, BINS[0]])[0], 1)

    def test_required_table(self):
        self.assertEqual(self.run_check(require={"gunc"})[0], 1)


if __name__ == "__main__":
    unittest.main()
