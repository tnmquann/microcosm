#!/usr/bin/env python3
"""`rgi bwt` for single-end long reads (Oxford Nanopore), run as: rgi_bwt_longread.py bwt -1 reads.fq.gz ...

RGI 6.0.5 sends single-end input to KMA with `-int`, which reads the file as interleaved pairs, and
has no option for error-prone reads. This runs KMA single-end (`-i`) with `-bcNano` instead, the
change of the community fork https://github.com/edwardbirdlab/rgi (commit 922e111, `--kma_ont`),
ported to the RGI version that microcosm pins. Extra KMA options come from RGI_KMA_LONGREAD_ARGS
(default `-bcNano`). Everything else is stock RGI.
"""
import os
import shlex
import sys

from app.BWT import BWT, logger
from app.MainBase import MainBase


def kma_single_end_command(read_one, threads, index_directory, output_sam_file, extra_args):
    return "kma -mem_mode -ex_mode -1t1 -vcf -i {} -t {} -t_db {} {} -o {}.temp -sam > {}".format(
        shlex.quote(str(read_one)), threads, index_directory, extra_args, output_sam_file, output_sam_file
    )


def align_kma_single_end(self, reference_genome, index_directory, output_sam_file):
    """Replaces BWT.align_kma_interleaved, which RGI calls for kma when there is no read two."""
    self.check_index(index_directory=index_directory, reference_genome=reference_genome)
    extra_args = os.environ.get("RGI_KMA_LONGREAD_ARGS", "-bcNano")
    cmd = kma_single_end_command(self.read_one, self.threads, index_directory, output_sam_file, extra_args)
    logger.info("align long reads (single-end): {}".format(cmd))
    status = os.system(cmd)
    if status != 0:
        sys.exit("kma failed (exit status {}): {}".format(status, cmd))


assert kma_single_end_command("r.fq.gz", 4, "db", "out.sam", "-bcNano") == \
    "kma -mem_mode -ex_mode -1t1 -vcf -i r.fq.gz -t 4 -t_db db -bcNano -o out.sam.temp -sam > out.sam"

if __name__ == "__main__":
    if "-2" in sys.argv[1:] or "--read_two" in sys.argv[1:]:
        sys.exit("rgi_bwt_longread.py is for single-end long reads; run plain `rgi bwt` for paired reads.")
    BWT.align_kma_interleaved = align_kma_single_end
    MainBase()
