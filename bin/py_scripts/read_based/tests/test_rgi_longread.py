import contextlib
import importlib.util
import io
import os
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
import rgi_longread_filter as rgi_filter  # noqa: E402

HEADER = "ARO Term\tAll Mapped Reads\tAverage Percent Coverage\tDrug Class\n"


class FilterTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)
        (self.tmp / "s1").mkdir()
        self.table = HEADER + "mecA\t10.00\t60.00\tpenam\nfew\t9.00\t100.00\t\nlow\t500.00\t59.99\tx; y\n"
        (self.tmp / "s1" / "s1.gene_mapping_data.txt").write_text(self.table)
        (self.tmp / "staged").mkdir()
        (self.tmp / "staged" / "s1").symlink_to(self.tmp / "s1")  # Nextflow stages output folders as symlinks

    def genes(self, *thresholds):
        out = self.tmp / f"out{len(list(self.tmp.iterdir()))}"
        with contextlib.redirect_stderr(io.StringIO()):
            rgi_filter.main([str(self.tmp / "staged"), "--outdir", str(out), *thresholds])
        text = (out / "s1.gene_mapping_data.filtered.txt").read_text()
        self.assertTrue(text.startswith(HEADER))
        return [line.split("\t")[0] for line in text.splitlines()[1:]], (out / "filter_summary.tsv").read_text().splitlines()[1]

    def test_both_thresholds_are_inclusive(self):
        genes, summary = self.genes("--min_reads", "10", "--min_coverage", "60")
        self.assertEqual(genes, ["mecA"])
        self.assertEqual(summary, "s1\t10\t60\t3\t1")

    def test_only_the_given_threshold_applies(self):
        self.assertEqual(self.genes("--min_reads", "10")[0], ["mecA", "low"])
        self.assertEqual(self.genes("--min_coverage", "60")[0], ["mecA", "few"])

    def test_original_is_untouched_and_missing_input_fails(self):
        self.genes("--min_reads", "1000")
        self.assertEqual((self.tmp / "s1" / "s1.gene_mapping_data.txt").read_text(), self.table)
        (self.tmp / "empty").mkdir()
        with self.assertRaises(SystemExit):
            rgi_filter.main([str(self.tmp / "empty"), "--outdir", str(self.tmp / "o")])


class WrapperTest(unittest.TestCase):
    """rgi_bwt_longread.py without RGI: app.BWT and app.MainBase are replaced by stand-ins."""

    def setUp(self):
        self.bwt = type("BWT", (), {"align_kma_interleaved": None})
        modules = {"app": types.ModuleType("app"), "app.BWT": types.ModuleType("app.BWT"), "app.MainBase": types.ModuleType("app.MainBase")}
        modules["app.BWT"].BWT, modules["app.BWT"].logger = self.bwt, mock.Mock()
        modules["app.MainBase"].MainBase = mock.Mock()
        patcher = mock.patch.dict(sys.modules, modules)
        patcher.start()
        self.addCleanup(patcher.stop)
        spec = importlib.util.spec_from_file_location("rgi_bwt_longread", SCRIPTS / "rgi_bwt_longread.py")
        self.wrapper = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.wrapper)

    def align(self, env, status=0):
        job = mock.Mock(read_one="my reads.fq.gz", threads=4)
        with mock.patch.dict(os.environ, env), mock.patch.object(self.wrapper.os, "system", return_value=status) as system:
            self.wrapper.align_kma_single_end(job, "ref.fa", "db/kma", "o.sam")
        return system.call_args[0][0]

    def test_kma_runs_single_end(self):
        command = self.align({"RGI_KMA_LONGREAD_ARGS": "-bcNano"})
        self.assertIn("-i 'my reads.fq.gz' ", command)
        self.assertIn(" -bcNano ", command)
        self.assertNotIn("-int", command)

    def test_empty_arguments_for_hifi(self):
        self.assertNotIn("-bcNano", self.align({"RGI_KMA_LONGREAD_ARGS": ""}))

    def test_kma_failure_stops(self):
        with self.assertRaises(SystemExit):
            self.align({}, status=256)


if __name__ == "__main__":
    unittest.main()
