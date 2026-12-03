"""YACHT representative mapping in merged_yacht_sourmash.py / yacht_representative.py / post_processing.py.

Synthetic YACHT database: config JSON, processed manifest and plain-JSON .sig files (k=31). A gather genome
``g`` that is not in the YACHT database shares hashes with YACHT genome ``R`` so that the max containment
ANI is 0.998 (mapped) or 0.97 (not mapped).

Needs pandas (+ openpyxl for the xlsx outputs); skipped where they are missing.
"""
from __future__ import annotations

import csv
import importlib.util
import io
import json
import logging
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import pandas as pd
    import openpyxl  # noqa: F401
except ImportError:  # pragma: no cover - host Python without pandas
    pd = None

HERE = Path(__file__).resolve().parents[1]
KSIZE = 31
SIZE = 2000  # hashes per sketch


def load(name: str):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def shared_for(ani: float) -> int:
    """Hashes two equal-size sketches must share for a given max containment ANI."""
    return round((ani ** KSIZE) * SIZE)


def write_sig(directory: Path, md5: str, name: str, hashes: list[int]) -> None:
    record = [{
        "class": "sourmash_signature", "name": name, "filename": f"{name}.fna.gz", "hash_function": "0.murmur64",
        "signatures": [{"num": 0, "ksize": KSIZE, "seed": 42, "max_hash": 18446744073709552,
                        "mins": sorted(hashes), "md5sum": md5, "molecule": "DNA"}],
        "version": 0.4,
    }]
    (directory / f"{md5}.sig").write_text(json.dumps(record))


GATHER_COLS = ["intersect_bp", "f_match", "f_unique_weighted", "median_abund", "name", "md5", "unique_intersect_bp",
               "query_name", "query_md5", "query_filename", "query_bp", "ksize", "scaled", "f_unique_to_query",
               "total_weighted_hashes", "lineage", "WGS_ID", "relative_abundance"]


def gather_row(sample: str, name: str, md5: str, weight: float, unique_bp: int) -> dict:
    return {
        "intersect_bp": unique_bp, "f_match": 0.5, "f_unique_weighted": weight, "median_abund": 1, "name": name,
        "md5": md5, "unique_intersect_bp": unique_bp, "query_name": sample, "query_md5": f"q{sample}",
        "query_filename": f"{sample}.fq.gz", "query_bp": 10_000_000, "ksize": KSIZE, "scaled": 1000,
        "f_unique_to_query": 0.1, "total_weighted_hashes": 10_000,
        "lineage": f"d__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G {name.split()[0]}", "WGS_ID": sample,
        "relative_abundance": unique_bp / 1000 / 10_000,
    }


@unittest.skipIf(pd is None, "pandas/openpyxl are not installed")
class YachtRepresentativeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.helper = load("yacht_representative")
        cls.merge_script = load("merged_yacht_sourmash")
        cls.post = load("post_processing")

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        (self.tmp / "out").mkdir()

    # -- fixtures ----------------------------------------------------------------------------
    def build_db(self, ani: float, *, signatures: bool = True) -> Path:
        db = self.tmp / "db"
        sigdir = db / "inter" / "signatures"
        sigdir.mkdir(parents=True)
        g_hashes = list(range(1, SIZE + 1))
        shared = shared_for(ani)
        r_hashes = g_hashes[:shared] + list(range(10**6, 10**6 + SIZE - shared))
        e_hashes = list(range(2 * 10**6, 2 * 10**6 + SIZE))
        far_hashes = g_hashes[:50] + list(range(3 * 10**6, 3 * 10**6 + SIZE - 50))
        if signatures:
            write_sig(sigdir, "md5g", "g Genus sp.", g_hashes)
            write_sig(sigdir, "md5R", "R Genus species", r_hashes)
            write_sig(sigdir, "md5E", "E Exact species", e_hashes)
            write_sig(sigdir, "md5F", "F Far species", far_hashes)
        else:
            sigdir.rmdir()
        with (db / "manifest.tsv").open("w") as handle:
            handle.write("organism_name\tmd5sum\tnum_unique_kmers_in_genome_sketch\tnum_total_kmers_in_genome_sketch\tgenome_scale_factor\n")
            for name, md5 in (("R Genus species", "md5R"), ("E Exact species", "md5E"), ("F Far species", "md5F")):
                handle.write(f"{name}\t{md5}\t{SIZE}\t{SIZE}\t1000\n")
        config = db / "db_config.json"
        config.write_text(json.dumps({
            "manifest_file_path": str(db / "manifest.tsv"), "intermediate_files_dir": str(db / "inter"),
            "scale": 1000, "ksize": KSIZE, "ani_thresh": 0.995,
        }))
        return config

    def write_inputs(self, r_file_name: str = "min_coverage0.05 | min_coverage0.01") -> None:
        sourmash = pd.DataFrame([
            gather_row("s1", "E Exact species", "md5E", 0.30, 3_000_000),
            gather_row("s1", "g Genus sp.", "md5g", 0.40, 4_000_000),
            # g also in sample s2, where R is not reported: no representative there
            gather_row("s2", "g Genus sp.", "md5g", 0.50, 5_000_000),
            gather_row("s2", "E Exact species", "md5E", 0.40, 4_000_000),
        ], columns=GATHER_COLS)
        unclassified = pd.DataFrame([
            {"name": "unclassified", "WGS_ID": "s1", "relative_abundance": 0.3},
            {"name": "unclassified", "WGS_ID": "s2", "relative_abundance": 0.1},
        ])
        sourmash = pd.concat([sourmash, unclassified], ignore_index=True)
        (self.tmp / "sm").mkdir(exist_ok=True)
        sourmash.to_csv(self.tmp / "sm" / "sourmash_mergedresults.csv", index=False)
        yacht = pd.DataFrame([
            ["E Exact species", "s1", "0.0 | 0.0", "1.0 | 1.0", "0.9 | 0.9", "min_coverage0.05 | min_coverage0.01"],
            ["R Genus species", "s1", "0.001", "0.97", "0.96", r_file_name],
            ["F Far species", "s1", "0.0", "0.99", "0.99", "min_coverage0.05"],
            ["E Exact species", "s2", "0.0", "1.0", "0.9", "min_coverage0.05"],
            ["F Far species", "s2", "0.0", "0.99", "0.99", "min_coverage0.05"],
        ], columns=["organism_name", "WGS_ID", "p_vals", "actual_confidence_with_coverage",
                    "alt_confidence_mut_rate_with_coverage", "file_name"])
        (self.tmp / "ya").mkdir(exist_ok=True)
        yacht.to_csv(self.tmp / "ya" / "yacht_merged_processed.csv", index=False)

    def run_merge(self, config: Path | None, *extra: str) -> pd.DataFrame:
        argv = ["-d1", str(self.tmp / "out"), "-d2", str(self.tmp / "sm"), "-d3", str(self.tmp / "ya"),
                "--remove_unclassified", "--min_coverage", "0.05", *extra]
        if config is not None:
            argv += ["--yacht_config", str(config)]
        self.assertEqual(self.merge_script.main(argv), 0)
        return pd.read_csv(self.tmp / "out" / "merged_sourmash_yacht.csv", keep_default_na=False, dtype=str)

    def post_process(self) -> list[dict]:
        out = self.tmp / "post"
        out.mkdir(exist_ok=True)
        code = self.post.main([
            "--input", str(self.tmp / "out" / "merged_sourmash_yacht.csv"), "--input_format", "raw_microcosm",
            "--min_coverage", "0.05", "--output", str(out), "--output_format", "default",
        ])
        self.assertEqual(code, 0)
        with next(out.glob("*.processed_microcosm.csv")).open(newline="") as handle:
            return list(csv.DictReader(handle))

    @staticmethod
    def row(frame: pd.DataFrame, sample: str, name: str) -> pd.Series:
        hits = frame[(frame["WGS_ID"] == sample) & (frame["organism_name"] == name)]
        assert len(hits) == 1, hits
        return hits.iloc[0]

    # -- tests -------------------------------------------------------------------------------
    def test_close_genome_is_mapped_to_representative(self):
        self.write_inputs()
        merged = self.run_merge(self.build_db(0.998))
        g = self.row(merged, "s1", "g Genus sp.")
        self.assertEqual(g["yacht_match"], "representative")
        self.assertEqual(g["yacht_representative"], "R Genus species")
        self.assertAlmostEqual(float(g["yacht_representative_ani"]), 0.998, places=3)
        # R's YACHT decision copied, gather columns and taxonomy kept
        self.assertEqual(g["file_name"], "min_coverage0.05 | min_coverage0.01")
        self.assertEqual(g["p_vals"], "0.001")
        self.assertEqual(g["actual_confidence_with_coverage"], "0.97")
        self.assertEqual(g["md5"], "md5g")
        self.assertTrue(g["lineage"].endswith("s__G g"))
        self.assertEqual(self.row(merged, "s1", "E Exact species")["yacht_match"], "exact")
        # the YACHT-only row of R and the synthetic unclassified row are not gather matches
        self.assertEqual(self.row(merged, "s1", "R Genus species")["yacht_match"], "")
        self.assertEqual(self.row(merged, "s1", "unclassified")["yacht_match"], "")
        # same genome in a sample where R was not reported: no representative (candidates are per sample)
        self.assertEqual(self.row(merged, "s2", "g Genus sp.")["yacht_match"], "none")

        processed = {(r["sample_name"], r["match_name"]): r for r in self.post_process()}
        kept = processed[("s1", "g Genus sp.")]
        self.assertEqual(kept["yacht_match"], "representative")
        self.assertEqual(kept["yacht_representative"], "R Genus species")
        self.assertAlmostEqual(float(kept["f_weighted_at_rank"]), 0.4)
        self.assertNotIn(("s2", "g Genus sp."), processed)

    def test_distant_genome_is_not_mapped_and_is_dropped(self):
        self.write_inputs()
        merged = self.run_merge(self.build_db(0.97))
        g = self.row(merged, "s1", "g Genus sp.")
        self.assertEqual(g["yacht_match"], "none")
        self.assertEqual(g["yacht_representative"], "")
        self.assertEqual(g["yacht_representative_ani"], "")
        self.assertEqual(g["file_name"], "")
        processed = {(r["sample_name"], r["match_name"]) for r in self.post_process()}
        self.assertNotIn(("s1", "g Genus sp."), processed)
        self.assertIn(("s1", "E Exact species"), processed)

    def test_representative_absent_at_min_coverage_drops_the_genome(self):
        self.write_inputs(r_file_name="min_coverage0.01")
        merged = self.run_merge(self.build_db(0.998))
        g = self.row(merged, "s1", "g Genus sp.")
        self.assertEqual(g["yacht_match"], "representative")
        self.assertEqual(g["file_name"], "min_coverage0.01")
        processed = {(r["sample_name"], r["match_name"]) for r in self.post_process()}
        self.assertNotIn(("s1", "g Genus sp."), processed)
        removeuncl = pd.read_csv(self.tmp / "out" / "merged_sourmash_yacht_removeuncl_mincoverage0.05.csv")
        self.assertNotIn("g Genus sp.", set(removeuncl["organism_name"]))

    def test_strongest_yacht_call_wins_among_close_siblings(self):
        # R2 is also >= 0.995 ANI to g but a bit further than R; YACHT called R only at 0.01 and R2 at 0.05
        self.write_inputs(r_file_name="min_coverage0.01")
        config = self.build_db(0.999)
        db = self.tmp / "db"
        g_hashes = list(range(1, SIZE + 1))
        shared = shared_for(0.997)
        write_sig(db / "inter" / "signatures", "md5R2", "R2 Genus species",
                  g_hashes[:shared] + list(range(5 * 10**6, 5 * 10**6 + SIZE - shared)))
        with (db / "manifest.tsv").open("a") as handle:
            handle.write(f"R2 Genus species\tmd5R2\t{SIZE}\t{SIZE}\t1000\n")
        yacht_path = self.tmp / "ya" / "yacht_merged_processed.csv"
        yacht = pd.read_csv(yacht_path)
        yacht.loc[len(yacht)] = ["R2 Genus species", "s1", "0.002", "0.95", "0.94", "min_coverage0.05 | min_coverage0.01"]
        yacht.to_csv(yacht_path, index=False)
        merged = self.run_merge(config)
        g = self.row(merged, "s1", "g Genus sp.")
        self.assertEqual(g["yacht_representative"], "R2 Genus species")
        self.assertAlmostEqual(float(g["yacht_representative_ani"]), 0.997, places=3)
        self.assertEqual(g["file_name"], "min_coverage0.05 | min_coverage0.01")
        processed = {(r["sample_name"], r["match_name"]) for r in self.post_process()}
        self.assertIn(("s1", "g Genus sp."), processed)

    def test_exact_rows_are_unchanged(self):
        self.write_inputs()
        sourmash = pd.read_csv(self.tmp / "sm" / "sourmash_mergedresults.csv").rename(columns={"name": "organism_name"})
        yacht = pd.read_csv(self.tmp / "ya" / "yacht_merged_processed.csv")
        before = pd.merge(sourmash, yacht, on=["organism_name", "WGS_ID"], how="outer")
        buffer = io.StringIO()
        before.to_csv(buffer, index=False)
        before_text = pd.read_csv(io.StringIO(buffer.getvalue()), keep_default_na=False, dtype=str)

        after = self.run_merge(self.build_db(0.998))
        self.assertEqual(list(after.columns), list(before.columns) + self.helper.AUDIT_COLUMNS)
        self.assertEqual(len(after), len(before_text))
        changed = after["yacht_match"].eq("representative")
        old_columns = list(before.columns)
        pd.testing.assert_frame_equal(
            after.loc[~changed, old_columns].reset_index(drop=True),
            before_text.loc[~changed.to_numpy(), old_columns].reset_index(drop=True),
        )
        self.assertEqual(int(changed.sum()), 1)

    def test_removeuncl_output_does_not_double_count(self):
        self.write_inputs()
        self.run_merge(self.build_db(0.998))
        out = pd.read_csv(self.tmp / "out" / "merged_sourmash_yacht_removeuncl_mincoverage0.05.csv")
        s1 = out[out["WGS_ID"] == "s1"]
        # R (YACHT-only, no gather row) carries no sourmash share and is not listed; g appears once with
        # its own share; E keeps its own share. Nothing of R is added on top of g.
        self.assertEqual(sorted(s1["organism_name"]), ["E Exact species", "g Genus sp."])
        self.assertAlmostEqual(s1["relative_abundance"].sum(), 1.0)
        shares = dict(zip(s1["organism_name"], s1["relative_abundance"]))
        self.assertAlmostEqual(shares["g Genus sp."], 0.4 / 0.7)
        self.assertAlmostEqual(shares["E Exact species"], 0.3 / 0.7)
        self.assertEqual(list(out.columns[-3:]), self.helper.AUDIT_COLUMNS)

    def test_missing_signatures_dir_falls_back_with_warning(self):
        self.write_inputs()
        config = self.build_db(0.998, signatures=False)
        with self.assertLogs("yacht_representative", level="WARNING") as logs:
            merged = self.run_merge(config)
        text = "\n".join(logs.output)
        self.assertIn("signatures directory not found", text)
        self.assertEqual(self.row(merged, "s1", "g Genus sp.")["yacht_match"], "none")
        self.assertEqual(self.row(merged, "s1", "E Exact species")["yacht_match"], "exact")

    def test_missing_config_falls_back_with_warning(self):
        self.write_inputs()
        with self.assertLogs("yacht_representative", level="WARNING") as logs:
            merged = self.run_merge(self.tmp / "nope_config.json")
        self.assertIn("cannot read YACHT config", "\n".join(logs.output))
        self.assertEqual(self.row(merged, "s1", "g Genus sp.")["yacht_match"], "none")

    def test_class_share_log_lines(self):
        self.write_inputs()
        with self.assertLogs("yacht_representative", level="INFO") as logs:
            self.run_merge(self.build_db(0.998))
        lines = {line.split("YACHT merge ")[1].split(":")[0]: line for line in logs.output if "YACHT merge" in line}
        self.assertIn("exact=0.429 representative=0.571 none=0.000", lines["s1"])
        self.assertTrue(lines["s1"].startswith("INFO"))
        # s2: g (0.5 of 0.9) has no representative -> WARNING (> 5 %), counted as "not in YACHT DB"
        self.assertTrue(lines["s2"].startswith("WARNING"))
        self.assertIn("none=0.556", lines["s2"])
        self.assertIn("not in YACHT DB 0.556", lines["s2"])

    def test_singlerun_script_maps_representative(self):
        """read_based_singlerun twin: process_singlesketch_results.py (one sample, YACHT xlsx input)."""
        single = load("process_singlesketch_results")
        config = self.build_db(0.998)
        gather = pd.DataFrame([
            gather_row("s1", "E Exact species", "md5E", 0.30, 3_000_000),
            gather_row("s1", "g Genus sp.", "md5g", 0.40, 4_000_000),
        ], columns=GATHER_COLS).drop(columns=["WGS_ID", "relative_abundance"])
        gather_path = self.tmp / "s1_gather.csv"
        gather.to_csv(gather_path, index=False)
        xlsx = self.tmp / "s1_yacht.xlsx"
        columns = ["organism_name", "p_vals", "actual_confidence_with_coverage", "alt_confidence_mut_rate_with_coverage"]
        with pd.ExcelWriter(xlsx) as writer:
            pd.DataFrame([["E Exact species", 0.0, 1.0, 0.9], ["R Genus species", 0.001, 0.97, 0.96]],
                         columns=columns).to_excel(writer, sheet_name="min_coverage0.05", index=False)
            pd.DataFrame([["E Exact species", 0.0, 1.0, 0.9]], columns=columns).to_excel(
                writer, sheet_name="min_coverage0.01", index=False)
        out = self.tmp / "s1_processedresult"
        argv = ["prog", "-s", "s1", "-g", str(gather_path), "-y", str(xlsx), "-o", str(out),
                "--remove_unclassified", "--min_coverage", "0.05", "--yacht_config", str(config)]
        old_argv, sys.argv = sys.argv, argv
        try:
            single.main()
        finally:
            sys.argv = old_argv
        merged = pd.read_csv(out / "s1_merged_sourmash_yacht.csv", keep_default_na=False, dtype=str)
        g = self.row(merged, "s1", "g Genus sp.")
        self.assertEqual(g["yacht_match"], "representative")
        self.assertEqual(g["yacht_representative"], "R Genus species")
        self.assertEqual(g["file_name"], "min_coverage0.05")
        final = pd.read_csv(out / "s1_final_mincoverage0.05.csv")
        self.assertEqual(sorted(final["organism_name"]), ["E Exact species", "g Genus sp."])
        self.assertAlmostEqual(final["relative_abundance"].sum(), 1.0)
        self.assertEqual(list(final.columns[-3:]), self.helper.AUDIT_COLUMNS)

    def test_containment_ani_formula(self):
        self.assertAlmostEqual(self.helper.containment_ani(shared_for(0.998), SIZE, SIZE, KSIZE), 0.998, places=4)
        self.assertEqual(self.helper.containment_ani(0, SIZE, SIZE, KSIZE), 0.0)
        # max containment: a small genome fully inside a bigger one is ANI 1
        self.assertAlmostEqual(self.helper.containment_ani(100, 100, 5000, KSIZE), 1.0)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    unittest.main()
