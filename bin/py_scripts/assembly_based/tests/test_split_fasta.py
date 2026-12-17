import gzip
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "split_fasta.py"


def fasta_records(path):
    records, name = [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            records.append([name, ""])
        else:
            records[-1][1] += line
    return [tuple(r) for r in records]


class SplitFastaTest(unittest.TestCase):
    def run_split(self, contigs, args, gz=True, name="MEGAHIT-MetaBAT2-s1.unbinned.fa"):
        tmp = tempfile.mkdtemp()
        text = "".join(f">{n} some description\n{s}\n" for n, s in contigs)
        path = Path(tmp) / (name + (".gz" if gz else ""))
        if gz:
            with gzip.open(path, "wt") as handle:
                handle.write(text)
        else:
            path.write_text(text)
        subprocess.run([sys.executable, str(SCRIPT), path.name, *map(str, args)], cwd=tmp, check=True, capture_output=True)
        return Path(tmp)

    def test_split_groups_and_order(self):
        contigs = [("short1", "A" * 50), ("long_b", "C" * 300), ("mid1", "G" * 150),
                   ("long_a", "T" * 400), ("long_c", "A" * 300), ("mid2", "C" * 120)]
        out = self.run_split(contigs, [200, 2, 100])
        base = out / "MEGAHIT-MetaBAT2-s1.unbinned"
        self.assertEqual(fasta_records(f"{base}.1.fa"), [("long_a", "T" * 400)])
        self.assertEqual(fasta_records(f"{base}.2.fa"), [("long_b", "C" * 300)])  # tie: input order
        self.assertFalse(Path(f"{base}.3.fa").exists())
        self.assertEqual([n for n, _ in fasta_records(f"{base}.pooled.fa")], ["mid1", "mid2", "long_c"])
        self.assertEqual([n for n, _ in fasta_records(f"{base}.remaining.fa")], ["short1"])

    def test_plain_input_and_empty_groups(self):
        out = self.run_split([("only", "ACGT" * 10)], [1000, 5, 100], gz=False, name="x.fasta")
        self.assertEqual(sorted(os.listdir(out)), ["x.fasta", "x.pooled.fa", "x.remaining.fa"])
        self.assertEqual(fasta_records(out / "x.pooled.fa"), [])
        self.assertEqual(fasta_records(out / "x.remaining.fa"), [("only", "ACGT" * 10)])

    def test_line_wrapping(self):
        out = self.run_split([("big", "A" * 130)], [100, 1, 10], name="y.fa")
        lines = (out / "y.1.fa").read_text().splitlines()
        self.assertEqual([len(l) for l in lines[1:]], [60, 60, 10])


if __name__ == "__main__":
    unittest.main()
