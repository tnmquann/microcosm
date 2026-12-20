#!/usr/bin/env python3
"""Check that every bin of a finished run is present in every post-binning table.

    check_bin_counts.py <outdir> [--bins_csv <file> ...] [--require checkm,checkm2,...]

The published bins (Binning/<binner>/bins) are the reference. Names are compared, not only counts, after removing the FASTA
extension. Tables that do not exist are skipped unless listed in --require. Exit code 1 when a table misses a bin, lists a bin
twice or lists an unknown bin. One exception: CheckM and CheckM2 leave out bins without any gene (tiny CONCOCT bins); such a bin is
only noted when GUNC counted 0 genes for it. The sourmash manifests are not published: give them with --bins_csv (CREATE_BINS_CSV work dirs).

Stub runs cannot be used: their tools write fixed names.
"""
import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

FASTA = re.compile(r"\.(fa|fasta|fna|fas)(\.gz)?$")
# <assembler>-<binner>[Refined]-<sample>, then the bin id
BIN_ID = re.compile(r"(?<=-CONCOCT-)(.+)_\d+$|(?<=-BinetteRefined-)(.+)_bin\d+$|(\.unbinned)?\.[^.]+$")

# source: (files below the output folder, column with the bin name)
TABLES = {
    "checkm": ("Binning/QC/CheckM/*_qa.t[sx][vt]", "Bin Id"),
    "checkm_summary": ("Binning/QC/checkm_summary.tsv", "Bin Id"),
    "checkm2": ("Binning/QC/CheckM2/*.tsv", "Name"),
    "checkm2_summary": ("Binning/QC/checkm2_summary.tsv", "Name"),
    "busco": ("Binning/QC/busco_summary.tsv", "Input_file"),
    "gunc": ("Binning/QC/GUNC/raw/*/*maxCSS_level.tsv", "genome"),
    "gunc_checkm": ("Binning/QC/gunc_checkm_summary.tsv", "genome"),
    "quast": ("Binning/QC/quast_summary.tsv", "Assembly"),
    "assembly_stats": ("Binning/QC/AssemblyStats/*.csv", "bin_name"),
    "tiara": ("Binning/Tiara/tiara_summary.tsv", "BinID"),
}


# tables without a row for a bin that has no gene
GENES_NEEDED = {"checkm", "checkm_summary", "checkm2", "checkm2_summary", "gunc_checkm"}


def bin_name(value: str) -> str:
    return FASTA.sub("", Path(value).name)


def bin_set(name: str) -> str:
    return BIN_ID.sub(lambda match: match.group(1) or match.group(2) or "", name)


def column(path: Path, name: str) -> list[str]:
    with path.open(newline="") as handle:
        first = handle.readline()
        handle.seek(0)
        rows = csv.DictReader(handle, delimiter="\t" if "\t" in first else ",")
        if name not in (rows.fieldnames or []):
            raise SystemExit(f"ERROR: no column '{name}' in {path}: {rows.fieldnames}")
        return [bin_name(row[name]) for row in rows]


def without_genes(outdir: Path) -> set[str]:
    """Bins for which GUNC called no gene."""
    names = set()
    for path in outdir.glob(TABLES["gunc"][0]):
        with path.open(newline="") as handle:
            names |= {bin_name(row["genome"]) for row in csv.DictReader(handle, delimiter="\t") if row["n_genes_called"] == "0"}
    return names


def published(outdir: Path) -> list[str]:
    files = [f for f in outdir.glob("Binning/*/bins/**/*") if f.is_file() and FASTA.search(f.name)]
    # single contigs split from the unbinned file are bins too; pooled/remaining files (discarded/) are not
    files += [f for f in outdir.glob("Binning/*/unbinned/*") if f.is_file() and re.search(r"\.unbinned\.\d+\.fa(\.gz)?$", f.name)]
    return [bin_name(f.name) for f in files]


def check(outdir: Path, bins_csv: list[Path], require: set[str]) -> int:
    expected = Counter(published(outdir))
    if not expected:
        raise SystemExit(f"ERROR: no bins below {outdir}/Binning/*/bins")
    found = {}
    for source, (pattern, name) in TABLES.items():
        files = sorted(outdir.glob(pattern))
        if files:
            found[source] = Counter(value for path in files for value in column(path, name))
    if bins_csv:
        found["sourmash_csv"] = Counter(value for path in bins_csv for value in column(path, "name"))

    problems = [f"{source}: no table found" for source in sorted(require - set(found))]
    problems += [f"published twice: {name}" for name, count in expected.items() if count > 1]
    no_genes = without_genes(outdir)
    for source, names in found.items():
        for name in sorted(set(expected) | set(names)):
            if not names[name] and name in no_genes and source in GENES_NEEDED:
                print(f"NOTE {source}: no row for {name} (no genes)", file=sys.stderr)
            elif names[name] != 1 or name not in expected:
                why = "unknown bin" if name not in expected else "missing" if not names[name] else f"{names[name]} rows"
                problems.append(f"{source}: {why}: {name}")

    sets = sorted({bin_set(name) for name in expected})
    print("\t".join(["bin_set", "published", *found]))
    for label in sets:
        counts = [sum(n for name, n in table.items() if bin_set(name) == label) for table in (expected, *found.values())]
        print("\t".join([label, *map(str, counts)]))
    print("\t".join(["total", *(str(sum(table.values())) for table in (expected, *found.values()))]))
    for problem in problems:
        print(f"FAIL {problem}", file=sys.stderr)
    print(f"{len(problems)} problem(s), {len(expected)} bins, {len(found)} tables")
    return 1 if problems else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--bins_csv", type=Path, nargs="*", default=[])
    parser.add_argument("--require", default="", help="comma-separated tables that must exist")
    args = parser.parse_args()
    return check(args.outdir, args.bins_csv, set(filter(None, args.require.split(","))))


if __name__ == "__main__":
    sys.exit(main())
