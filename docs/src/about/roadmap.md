# Roadmap

## Workflow Overview

**Note:** The workflow diagram below outlines features and modules that are *planned* for future upgrades. Some components shown may not be available in the current release.

<p align="center">
  <img src="https://github.com/tnmquann/microcosm/blob/main/docs/images/microcosm_roadmap_metromap_light.png" width="70%" alt="microcosm roadmap workflow diagram"/>
</p>

## Development Roadmap

### Done in 2.0.2

- **COMEBin 1.1.0** with a marker seed fallback (`--comebin_seed_fallback`) for samples dominated by one genome; optional embeddings output (`--comebin_save_embeddings`).
- **SemiBin2 2.6.2**, **MetaBAT2 2.18**, **Binette 1.4.1**; VAMB writes only bins ≥ 200 kb (`--vamb_minfasta`).
- GUNC 1.1.0 database names (`--gunc_database_type`); SPAdes outputs in one folder per sample; assembly QC in `Assembly/QC-<assembler>/`.
- Every binner hands over `.fa.gz` bins, so CheckM, GUNC, Tiara, QUAST and sourmash all see the same set of bins (re-release of 2026-12-19).

### Done in 2.0.1

- sourmash gather matches to genomes removed by YACHT's ANI dereplication keep a YACHT decision through their
  representative (`yacht_match`, `yacht_representative`, `yacht_representative_ani`).
- MultiQC abundance plots follow `--microcosm_datatype` and `--sylph_datatype`; sylph-tax plot per rank.

### Done in 2.0.0

- **Export to [`phyloseq`](https://joey711.github.io/phyloseq/) format** (`--readbased_postprocess phyloseq`), also for sylph profiles.
- **AMR screening from MAGs** and from standalone genomes (`--enable_bacterial_downstream`, `--genome_input`).
- **Bacterial typing:** general typing, *Klebsiella* (Kleborate) and *Salmonella* (SISTR, SeqSero2, GenoTyphi, Paratype); each tool can be skipped.
- **sylph** read-based profiling and the **GTDB-Tk** bin classifier.
- One **MultiQC** report per run.

### Planned

- **Plasmid Recovery:**
  Develop tools for identifying and recovering plasmid sequences from metagenomic data (plasmid contigs are already flagged by geNomad).

- **More species-specific typing:**
  e.g. *Enterobacter* and other priority pathogens.

- **Long-read Metagenome Support:**
  Extend pipeline compatibility to handle long-read sequencing data, broadening the range of supported technologies.

- **Read preprocessing:** PhiX removal and depth normalization (BBNorm).

If you have suggestions or specific needs, please reach out or contribute via GitHub. Our goal is to make **microcosm** as user-friendly and versatile as possible.
