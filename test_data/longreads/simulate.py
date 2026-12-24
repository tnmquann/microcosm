#!/usr/bin/env python3
"""Rebuild the simulated long-read fixtures of this folder (standard library only, fixed seeds).

usage: python3 simulate.py [outdir]   (default: this folder)

  sim_ont.fastq.gz   ONT-like reads (mean Q ~14), sim_hifi.fastq.gz  PacBio HiFi-like reads (Q ~30)
Read names give the origin, so tests can check what every step removed:
  target_*  Thermodesulfobium narugense (GCF_000212395.1, in the mock sourmash / YACHT / sylph databases)
  host_*    human chr21 region of test_data/hostile
  short_*   target reads of 60-180 bp (below --longread_min_length 200)
  lowq_*    target reads with mean Q ~4 (below --longread_min_quality 7; ONT only)
"""
import gzip
import random
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def sequences(path):
    text = gzip.open(path, "rt").read().upper()
    return ["".join(record.split("\n")[1:]) for record in text.split(">")[1:]]


def simulate(rng, template, mean_q):
    """Errors follow the base qualities: 40% substitutions, 30% insertions, 30% deletions."""
    bases, quals = [], []
    for base in template:
        q = min(50, max(2, round(rng.gauss(mean_q, 3))))
        kind = rng.random() if rng.random() < 10 ** (-q / 10) else 1
        if kind < 0.3:
            continue
        bases.append(rng.choice("ACGT".replace(base, "")) if kind < 0.7 else base)
        quals.append(chr(q + 33))
        if 0.7 <= kind < 1:
            bases.append(rng.choice("ACGT"))
            quals.append(chr(q + 33))
    return "".join(bases), "".join(quals)


def fragment(rng, sources, length):
    while True:
        source = rng.choices(sources, weights=[len(s) for s in sources])[0]
        size = min(length, len(source))
        start = rng.randrange(len(source) - size + 1)
        piece = source[start:start + size]
        if "N" not in piece:
            return piece.translate(COMPLEMENT)[::-1] if rng.random() < 0.5 else piece


def main():
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
    outdir.mkdir(parents=True, exist_ok=True)
    target = sequences(HERE.parent / "GCF_000212395.1_genomic.fna.gz")
    host = [block for seq in sequences(HERE.parent / "hostile" / "genome.hg38.chr21_10000bp_region.fa.gz") for block in re.findall(r"[ACGT]{5000,}", seq)]
    for name, seed, quality, counts in (("sim_ont", 21, 14, dict(target=170, host=30, short=20, lowq=20)),
                                        ("sim_hifi", 22, 30, dict(target=170, host=30, short=20))):
        rng = random.Random(seed)
        reads = []
        for kind, count in counts.items():
            for i in range(count):
                length = rng.randint(60, 180) if kind == "short" else int(min(12000, max(600, rng.lognormvariate(7.9, 0.5))))
                seq, qual = simulate(rng, fragment(rng, host if kind == "host" else target, length), 4 if kind == "lowq" else quality)
                reads.append(f"@{kind}_{i + 1}\n{seq}\n+\n{qual}\n")
        rng.shuffle(reads)
        with open(outdir / f"{name}.fastq.gz", "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as out:
            out.write("".join(reads).encode())


if __name__ == "__main__":
    main()
