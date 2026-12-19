"""assembly_stats.py: every bin keeps its own name, whatever the FASTA extension."""
import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "assembly_stats.py"


@unittest.skipUnless(find_spec("Bio"), "Biopython not installed")
class TestAssemblyStats(unittest.TestCase):
    def test_bin_names(self):
        files = {
            "MEGAHIT-VAMB-s1.1.fa.gz": "MEGAHIT-VAMB-s1.1",
            "MEGAHIT-VAMB-s1.10.fna.gz": "MEGAHIT-VAMB-s1.10",
            "MEGAHIT-MetaBAT2Refined-s1.23.fa": "MEGAHIT-MetaBAT2Refined-s1.23",  # DAS Tool: was cut to ...-s1
            "MEGAHIT-MetaBAT2Refined-s1.24.fa": "MEGAHIT-MetaBAT2Refined-s1.24",
            "MEGAHIT-BinetteRefined-s1_bin3.fa": "MEGAHIT-BinetteRefined-s1_bin3",
            "genome.v2.fas": "genome.v2",
            "genome.v3.fasta": "genome.v3",
        }
        with tempfile.TemporaryDirectory() as tmp:
            bins = Path(tmp, "bins")
            bins.mkdir()
            for name in files:
                opener = gzip.open if name.endswith(".gz") else open
                with opener(bins / name, "wt") as handle:
                    handle.write(">c1\nACGTNNACGT\n")
            subprocess.run([sys.executable, SCRIPT, "--fasta_dir", bins, "--output", "s"], check=True, cwd=tmp)
            with open(Path(tmp, "s.assembly_stats.csv"), newline="") as handle:
                names = [row["bin_name"] for row in csv.DictReader(handle)]
        self.assertEqual(sorted(names), sorted(files.values()))


if __name__ == "__main__":
    unittest.main()
