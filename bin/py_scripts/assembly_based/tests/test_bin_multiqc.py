import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import bin_multiqc  # noqa: E402

TAX = """query_name,status,rank,fraction,lineage,query_md5,query_filename,f_weighted_at_rank,bp_match_at_rank,query_ani_at_rank
MEGAHIT-COMEBin-s1.1,match,species,0.7,d__Bacteria;p__P;c__C;o__O;f__F;g__Salmonella;s__Salmonella enterica,x,f,0.7,1,0.99
MEGAHIT-COMEBin-s1.2,match,genus,0.4,d__Bacteria;p__P;c__C;o__O;f__F;g__Klebsiella,x,f,0.4,1,0.95
MEGAHIT-MetaBAT2-s1.1,nomatch,,0,,x,f,0,0,0
"""


def write(path: Path, rows: list[list[str]]) -> Path:
    with path.open("w", newline="") as handle:
        csv.writer(handle, delimiter="\t").writerows(rows)
    return path


class BinMultiqcTest(unittest.TestCase):
    def test_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "tax.csv").write_text(TAX)
            checkm2 = write(tmp / "checkm2_summary.tsv", [["Name", "Completeness", "Contamination", "Completeness_Model_Used"], ["MEGAHIT-COMEBin-s1.1", "98.5", "1.2", "NN"]])
            busco = write(tmp / "busco_summary.tsv", [["Input_file", "Dataset", "Complete"], ["MEGAHIT-COMEBin-s1.1.fa", "bacteria_odb12", "90.1"]])
            quast = write(tmp / "quast_summary.tsv", [["Assembly", "# contigs (>= 0 bp)", "Total length (>= 0 bp)", "N50", "GC (%)"],
                                                       ["MEGAHIT-COMEBin-s1.1.fa.gz", "10", "5000000", "90000", "52.1"],
                                                       ["MEGAHIT-COMEBin-s1.2.fa.gz", "20", "4000000", "50000", "57.0"]])
            out = tmp / "out"
            self.assertEqual(bin_multiqc.main(["--taxgenome", str(tmp / "tax.csv"), "--qc", str(checkm2), str(busco), "--quast", str(quast), "--outdir", str(out)]), 0)

            plot = json.loads((out / "bin_taxonomy_mqc.json").read_text())
            labels = plot["pconfig"]["data_labels"]
            species = plot["data"][labels.index("Species")]
            self.assertEqual(species["MEGAHIT-COMEBin-s1"], {"s__Salmonella enterica": 1, "zzy_other": 0, "zzz_unclassified": 1})
            self.assertEqual(species["MEGAHIT-MetaBAT2-s1"]["zzz_unclassified"], 1)
            genus = plot["data"][labels.index("Genus")]
            self.assertEqual(genus["MEGAHIT-COMEBin-s1"]["g__Klebsiella"], 1)

            table = json.loads((out / "bin_summary_mqc.json").read_text())
            row = table["data"]["MEGAHIT-COMEBin-s1.1"]
            self.assertEqual((row["checkm2_completeness"], row["busco_complete"], row["n50"], row["taxon"]), (98.5, 90.1, 90000.0, "s__Salmonella enterica"))
            self.assertEqual(table["data"]["MEGAHIT-MetaBAT2-s1.1"]["taxon"], "unclassified")
            self.assertNotIn("checkm_completeness", table["headers"])

            report = list(csv.reader((out / "report_bins.tsv").open(), delimiter="\t"))
            self.assertEqual(report[0], ["Assembly", "MEGAHIT-COMEBin-s1.1.fa.gz", "MEGAHIT-COMEBin-s1.2.fa.gz"])
            self.assertIn(["N50", "90000", "50000"], report)

    def test_bin_set(self):
        # one label per bin set, whatever the binner's bin id looks like
        cases = {
            "MEGAHIT-VAMB-s1.12": "MEGAHIT-VAMB-s1",
            "MEGAHIT-MaxBin2-s.1.001": "MEGAHIT-MaxBin2-s.1",
            "MEGAHIT-SemiBin2-s_1.SemiBin_7": "MEGAHIT-SemiBin2-s_1",
            "MEGAHIT-MetaBAT2-s1.unbinned.3": "MEGAHIT-MetaBAT2-s1",
            "SPAdes-CONCOCT-s_1_12": "SPAdes-CONCOCT-s_1",
            "SPAdes-CONCOCTRefined-s1.12": "SPAdes-CONCOCTRefined-s1",
            "SPAdes-BinetteRefined-s.1_bin12": "SPAdes-BinetteRefined-s.1",
            "genome": "genome",
        }
        self.assertEqual({name: bin_multiqc.bin_set(name) for name in cases}, cases)

    def test_gtdbtk_label(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "tax.csv").write_text(TAX)
            bin_multiqc.main(["--taxgenome", str(Path(tmp) / "tax.csv"), "--classifier", "gtdbtk", "--outdir", tmp])
            plot = json.loads((Path(tmp) / "bin_taxonomy_mqc.json").read_text())
            self.assertEqual(plot["section_name"], "Bin taxonomy (GTDB-Tk)")
            gtdb = Path(tmp) / "gtdb.csv"
            gtdb.write_text("query_name,status,rank,lineage,classification_method,closest_genome_reference,closest_genome_ani,note,warnings\n"
                            "MEGAHIT-COMEBin-s1.1,match,species,d__Bacteria;g__Salmonella;s__Salmonella enterica,ani_screen,GCF_1,99.1,,\n")
            bin_multiqc.main(["--taxgenome", str(gtdb), "--classifier", "gtdbtk", "--outdir", tmp])
            row = json.loads((Path(tmp) / "bin_summary_mqc.json").read_text())["data"]["MEGAHIT-COMEBin-s1.1"]
            self.assertEqual((row["gtdb_ani"], row["gtdb_method"]), (99.1, "ani_screen"))
            self.assertIn("Taxonomy/GTDB-Tk/", plot["description"])

    def test_no_inputs_writes_nothing(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(bin_multiqc.main(["--outdir", tmp]), 0)
            self.assertEqual(list(Path(tmp).iterdir()), [])


if __name__ == "__main__":
    unittest.main()
