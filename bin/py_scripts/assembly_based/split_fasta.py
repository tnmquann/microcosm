#!/usr/bin/env python3
"""Split the unbinned contigs of one binner into files for downstream analysis.

Usage: split_fasta.py <unbinned.fa[.gz]> <min_length_unbinned_contigs> <max_unbinned_contigs> <min_contig_size>

For an input <base>.fa[.gz] (extensions .fa, .fasta, .fna, optionally gzipped) it writes:
  <base>.<N>.fa      one file per long contig: contigs >= min_length_unbinned_contigs, longest first, at most
                     max_unbinned_contigs files (N = 1, 2, ...)
  <base>.pooled.fa   long contigs beyond max_unbinned_contigs, plus contigs >= min_contig_size
  <base>.remaining.fa  contigs < min_contig_size
pooled and remaining are always written (possibly empty). Standard library only.
"""

import gzip
import re
import sys
from pathlib import Path

FASTA_SUFFIX = re.compile(r"\.(fasta|fa|fna)$")
LINE_WIDTH = 60


def read_fasta(path):
    """Yield (identifier, sequence) pairs; the identifier is the header up to the first whitespace."""
    opener = gzip.open if str(path).endswith(".gz") else open
    name, chunks = None, []
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                fields = line[1:].split()
                name, chunks = (fields[0] if fields else ""), []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def write_fasta(path, records):
    with open(path, "w") as out:
        for name, seq in records:
            out.write(f">{name}\n")
            for start in range(0, len(seq), LINE_WIDTH):
                out.write(seq[start:start + LINE_WIDTH] + "\n")


def output_base(path):
    name = str(path)
    if name.endswith(".gz"):
        name = name[:-3]
    return FASTA_SUFFIX.sub("", name)


def split_contigs(records, min_long, max_files, min_keep):
    """Return (long contigs kept as single files, pooled, remaining), keeping input order inside each group."""
    long_contigs, pooled, remaining = [], [], []
    for name, seq in records:
        if len(seq) >= min_long:
            long_contigs.append((name, seq))
        elif len(seq) >= min_keep:
            pooled.append((name, seq))
        else:
            remaining.append((name, seq))
    # longest first; ties keep the input order (sorted is stable)
    long_contigs = sorted(long_contigs, key=lambda rec: len(rec[1]), reverse=True)
    singles = long_contigs[:max_files]
    pooled.extend(long_contigs[max_files:])
    return singles, pooled, remaining


def main(argv):
    if len(argv) != 5:
        sys.exit(__doc__)
    fasta = Path(argv[1])
    min_long, max_files, min_keep = int(argv[2]), int(argv[3]), int(argv[4])
    base = output_base(fasta)
    singles, pooled, remaining = split_contigs(read_fasta(fasta), min_long, max_files, min_keep)
    for number, record in enumerate(singles, start=1):
        target = f"{base}.{number}.fa"
        print(f"write {target}")
        write_fasta(target, [record])
    for label, group in (("pooled", pooled), ("remaining", remaining)):
        target = f"{base}.{label}.fa"
        print(f"write {target}")
        write_fasta(target, group)


if __name__ == "__main__":
    main(sys.argv)
