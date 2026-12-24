#!/usr/bin/env python3
"""Filtered copy of the RGI bwt gene tables of long-read samples (EXPERIMENTAL).

Reads every *.gene_mapping_data.txt below the given folders and writes, into --outdir:
  <sample>.gene_mapping_data.filtered.txt  rows with All Mapped Reads >= --min_reads and
                                           Average Percent Coverage >= --min_coverage, otherwise unchanged
  filter_summary.tsv                       thresholds and number of genes before / after, per sample
The input files are not changed. The thresholds are the ones of the MultiQC long-read section (tool_multiqc.py).
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

VERSION = "1.0.0"
SUFFIX = ".gene_mapping_data.txt"
READS, COVERAGE = "All Mapped Reads", "Average Percent Coverage"


def filter_table(source: Path, target: Path, min_reads: float, min_coverage: float) -> tuple[int, int]:
    with source.open(newline="") as handle:
        header, *rows = handle.read().splitlines(keepends=True) or [""]
    columns = header.rstrip("\r\n").split("\t")
    if missing := {READS, COVERAGE} - set(columns):
        raise SystemExit(f"{source}: no column {', '.join(sorted(missing))}")
    reads, coverage = columns.index(READS), columns.index(COVERAGE)
    rows = [row for row in rows if row.strip()]
    kept = [row for row in rows if float(row.split("\t")[reads]) >= min_reads and float(row.split("\t")[coverage]) >= min_coverage]
    with target.open("w", newline="") as handle:
        handle.writelines([header, *kept])
    return len(rows), len(kept)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folders", type=Path, nargs="+", help="RGI bwt result folders")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--min_reads", type=float, default=0)
    parser.add_argument("--min_coverage", type=float, default=0)
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args(argv)

    # os.walk, not rglob: Nextflow stages folders as symlinks, which rglob does not enter
    sources = sorted((Path(root) / name for folder in args.folders for root, _dirs, names in os.walk(folder, followlinks=True)
                      for name in names if name.endswith(SUFFIX)), key=lambda path: path.name)
    if not sources:
        raise SystemExit(f"No *{SUFFIX} file found in: {' '.join(map(str, args.folders))}")
    args.outdir.mkdir(parents=True, exist_ok=True)
    lines = ["sample\tmin_reads\tmin_coverage\tgenes\tgenes_kept\n"]
    for source in sources:
        sample = source.name.removesuffix(SUFFIX)
        target = args.outdir / f"{sample}.gene_mapping_data.filtered.txt"
        if target.exists():
            raise SystemExit(f"Two RGI bwt gene tables are named {source.name}")
        total, kept = filter_table(source, target, args.min_reads, args.min_coverage)
        lines.append(f"{sample}\t{args.min_reads:g}\t{args.min_coverage:g}\t{total}\t{kept}\n")
    (args.outdir / "filter_summary.tsv").write_text("".join(lines))
    print("".join(lines), file=sys.stderr, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
