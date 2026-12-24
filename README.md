<div align="center">

<img src="docs/images/microcosm_logo.png" width="420" alt="microcosm"/>

### Short-read metagenomics, from reads to typed bacterial genomes

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with apptainer](https://img.shields.io/badge/run%20with-apptainer-1d355c.svg?labelColor=000000)](https://apptainer.org/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![run with slurm](https://img.shields.io/badge/run%20with-slurm-1AAEE8.svg?labelColor=000000)](https://www.schedmd.com)

<p>
<a href="https://github.com/tnmquann/microcosm/wiki/Quick-start"><b>Quick start</b></a> ·
<a href="https://github.com/tnmquann/microcosm/wiki"><b>Documentation</b></a> ·
<a href="https://github.com/tnmquann/microcosm/wiki/microcosm-cookbook"><b>Cookbook</b></a> ·
<a href="https://github.com/tnmquann/microcosm/releases/tag/2.0.2"><b>Release notes</b></a> ·
<a href="https://github.com/tnmquann/microcosm/issues"><b>Report an issue</b></a>
</p>

</div>

---

**microcosm** (formerly **metaflow**) is a modular [Nextflow](https://www.nextflow.io/) pipeline for Illumina
short-read shotgun metagenomes. It combines fast read-based profiling, genome-resolved analysis and a bacterial
typing / AMR layer, and summarises every run in one MultiQC report. It is built for molecular epidemiology
(outbreak investigation, surveillance) and tuned to run on modest hardware. The design follows the concepts of
[nf-core/mag](https://nf-co.re/mag/latest/) and [SOMA](https://github.com/ukhsa-collaboration/SOMA).

> [!NOTE]
> **microcosm 2.0.2** (second patch of 2.0.0, the first release under the new name) needs **Nextflow ≥ 26.04**. It updates the binning tools and puts SPAdes files in one folder per sample; see the [changelog](CHANGELOG.md). It was published again on 2026-12-20 with fixes for bins that were lost or mislabelled after binning: if you downloaded 2.0.2 before that day, run `nextflow drop tnmquann/microcosm && nextflow pull tnmquann/microcosm -r 2.0.2`.
> **Long reads (beta):** `2.1.0-beta.1` adds Oxford Nanopore and PacBio HiFi reads to read-based profiling; see [Long reads](#long-reads-beta).
> Coming from metaflow 1.x? Read [Upgrading from metaflow 1.x](#upgrading-from-metaflow-1x).

<table>
<tr>
<td width="50%" valign="top">

#### Read-based profiling
- **sourmash + YACHT** (default) or **sylph** (+ sylph-tax), or both
- AMR genes on reads with **RGI bwt**
- Ready-to-use **phyloseq** and **taxburst** tables

</td>
<td width="50%" valign="top">

#### Genome-resolved metagenomics
- **MEGAHIT / metaSPAdes**, contig analysis (geNomad, Tiara, skani)
- Six binners, **Binette / DAS Tool** refinement
- **CheckM2, CheckM, BUSCO, GUNC**; sourmash or **GTDB-Tk**

</td>
</tr>
<tr>
<td width="50%" valign="top">

#### Bacterial genome analysis
- MLST, VirulenceFinder, PlasmidFinder
- **AMRFinderPlus, ABRicate, RGI, ResFinder, DeepARG** → hAMRonization + ARGnorm
- **Kleborate** for *Klebsiella*/*E. coli*; **SISTR, SeqSero2, GenoTyphi, Paratype** for *Salmonella*

</td>
<td width="50%" valign="top">

#### One report per run
- **MultiQC** report from read QC to typed genomes
- One file with every tool version
- Run summary of the parameters you changed

</td>
</tr>
</table>

<p align="center">
  <img src="docs/images/microcosm_currentbeta_cleaned_metromap_light.png" width="85%" alt="microcosm workflow"/>
</p>

## Contents

<table>
<tr>
<td valign="top">

**Get started**
- [Pipeline at a glance](#pipeline-at-a-glance)
- [Requirements](#requirements-and-installation)
- [Inputs](#input-specifications)
- [Quick start](#quick-start)

</td>
<td valign="top">

**Analyses**
- [Read-based analysis](#read-based-analysis)
- [Assembly-based analysis](#assembly-based-analysis)
- [Bacterial genome analysis](#bacterial-genome-analysis)
- [MultiQC report](#multiqc-report)

</td>
<td valign="top">

**Reference**
- [Output structure](#output-structure)
- [Upgrading from metaflow 1.x](#upgrading-from-metaflow-1x)
- [Citation](#citation)
- [Full documentation (wiki)](https://github.com/tnmquann/microcosm/wiki)

</td>
</tr>
</table>

## Pipeline at a glance

| Stage | Tools | Turned on by |
|:---|:---|:---|
| **Read QC and host removal** | FastQC, fastp, hostile | always (`--skip_preprocess` to skip) |
| **Read-based profiling** | sourmash + YACHT (`microcosm`), sylph (+ sylph-tax) | `--enable_readbase`, `--readbased_taxotools` |
| **Read-based post-processing** | standard table, phyloseq, taxburst | `--readbased_postprocess` |
| **Read-based AMR genes** | RGI bwt (CARD) | `--enable_rgi_bwt` |
| **Assembly** | MEGAHIT, metaSPAdes, QUAST | default route (no `--enable_readbase`) |
| **Read mapping** | Bowtie2 or BWA-MEM2, once per assembly | `--binprepare_mappertool` |
| **Contig analysis** | SeqKit, samtools coverage, Pyrodigal / Prokka, geNomad, Tiara, skani | default (each step can be skipped) |
| **Binning and refinement** | MetaBAT2, MaxBin2, COMEBin, SemiBin2, CONCOCT, VAMB; Binette / DAS Tool | default |
| **Bin QC** | CheckM2, CheckM, BUSCO, GUNC, QUAST, `assembly_stats.py`, Tiara | `--binqc_tool`, `--run_gunc`, `--bin_domain_classification` |
| **Bin annotation and taxonomy** | Prokka / Bakta; sourmash / GTDB-Tk | `--bin_annotation_tool`, `--bin_classifier` |
| **Bacterial genome analysis** | typing, AMR, *Klebsiella*, *Salmonella* | `--enable_bacterial_downstream` or `--genome_input` |
| **Report** | MultiQC, software versions, run summary | always (`--skip_multiqc` to skip) |

## Requirements and installation

| | |
|:---|:---|
| **Workflow engine** | Nextflow **≥ 26.04.0** (strict syntax), Java 17+ |
| **Software** | one profile: `singularity`, `apptainer`, `docker` or `conda`; GPU (COMEBin, SemiBin2, VAMB): add `gpu` (e.g. `docker,gpu`) and set `process { withLabel: process_gpu { accelerator = 1 } }` in a `-c` config |
| **System** | Linux or macOS (Windows through WSL) |
| **Memory** | 32 GB for MEGAHIT; up to 128 GB for metaSPAdes and GTDB-Tk |
| **Disk** | ≥ 256 GB for databases, environments and work files |

```bash
nextflow pull tnmquann/microcosm -r 2.0.2
nextflow run tnmquann/microcosm -r 2.0.2 --help
```

| Database | Who gets it |
|:---|:---|
| sourmash + lineages, YACHT, sylph, skani, GTDB-Tk | **you** ([how](https://github.com/tnmquann/microcosm/wiki/Installation#database-preparation)) |
| hostile, CARD, geNomad, CheckM, CheckM2, GUNC, Bakta, AMRFinderPlus, ResFinder, DeepARG, VirulenceFinder, Paratype | **the pipeline**, when no path is given; saved to `<outdir>/Databases/` for reuse |

> [!CAUTION]
> sourmash and YACHT databases must be built with the same reference set, k-mer size and scaled value.
> YACHT keeps one genome per group closer than the `ani_thresh` its database was built with (your choice when you run
> `yacht train`, e.g. 0.995), so build the sourmash gather database
> from the genomes kept in the YACHT database (e.g. GTDB representatives for both). If the gather database is larger
> (e.g. all GTDB genomes), gather can pick genomes YACHT removed; microcosm then uses their YACHT representative
> ([details](#yacht-representatives)).

## Input specifications

<table>
<tr><th width="50%">Reads: <code>--input</code></th><th width="50%">Genomes: <code>--genome_input</code></th></tr>
<tr>
<td valign="top">

```csv
sample_id,run_id,group,short_reads_1,short_reads_2,long_reads
s1,1,0,data/s1_1.fq.gz,data/s1_2.fq.gz,
s2,1,0,data/s2_1.fq.gz,data/s2_2.fq.gz,
```

- CSV (`--input_format csv`, default) or a folder of paired FASTQ (`*_1/*_2` or `*_R1/*_R2`, `--input_format directory`)
- Long reads (beta): one gzipped FASTQ in `long_reads`, optional column `long_reads_platform`; see [Long reads](#long-reads-beta)
- Pre-computed assemblies: `--assembly_input` (`sample_id,run_id,group,assembler,fasta`)

</td>
<td valign="top">

```csv
sample_id,fasta,lineage
kpn1,genomes/kpn1.fasta.gz,
sty1,genomes/sty1.fasta.gz,d__Bacteria;...;s__Salmonella enterica
```

- Runs **only** the bacterial genome analysis (no reads needed)
- Blank `lineage` → classified by sourmash or GTDB-Tk
- Relative paths are read from the CSV folder; example in `test_data/bacterial_genomes/`

</td>
</tr>
</table>

## Quick start

<details open>
<summary><b>Read-based profiling</b>: who is in my samples, and which AMR genes are in the reads?</summary>

```bash
nextflow run tnmquann/microcosm -r 2.0.2 -profile singularity \
    --input samples.csv --outdir project_A --enable_readbase \
    --sourmash_database /db/gtdb-rs226-reps.k31.rocksdb --sourmash_taxonomy_csv /db/gtdb-rs226.lineages.csv \
    --yacht_database /db/yacht_rs226_k31.json \
    --enable_rgi_bwt --readbased_postprocess all
```
</details>

<details>
<summary><b>Read-based profiling with sylph</b></summary>

```bash
nextflow run tnmquann/microcosm -r 2.0.2 -profile singularity \
    --input samples.csv --outdir project_A_sylph --enable_readbase --readbased_taxotools sylph \
    --sylph_database /db/gtdb-r226-c200-dbv2.syl2db \
    --enable_sylphtax --sylph_taxonomy /db/gtdb_r226_metadata.tsv.gz
```
</details>

<details>
<summary><b>Genome-resolved analysis + typing and AMR of the bacterial bins</b></summary>

```bash
nextflow run tnmquann/microcosm -r 2.0.2 -profile singularity \
    --input samples.csv --outdir project_B \
    --sourmash_database /db/gtdb-rs226-k51.rocksdb --sourmash_ksize 51 --sourmash_taxonomy_csv /db/gtdb-rs226.lineages.csv \
    --binqc_tool checkm2,busco --run_gunc --enable_bacterial_downstream
```
</details>

<details>
<summary><b>Typing and AMR of your own genome FASTA files</b> (classified with GTDB-Tk)</summary>

```bash
nextflow run tnmquann/microcosm -r 2.0.2 -profile singularity \
    --genome_input genomes.csv --outdir project_C \
    --bin_classifier gtdbtk --gtdbtk_db /db/gtdbtk/release226
```
</details>

> [!TIP]
> Add `-resume` to continue a stopped run, and `--max_cpus 16 --max_memory 64.GB` to cap the machine use.
> More recipes: [Cookbook](https://github.com/tnmquann/microcosm/wiki/microcosm-cookbook).

## Long reads (beta)

`2.1.0-beta.1` profiles Oxford Nanopore and PacBio HiFi reads with the read-based route (`--enable_readbase`). Long-read assembly,
binning and samples with both read types are not supported yet. Short-read and long-read samples can share one CSV:

```csv
sample_id,run_id,group,short_reads_1,short_reads_2,long_reads,long_reads_platform
s1,1,0,data/s1_1.fq.gz,data/s1_2.fq.gz,,
s2,1,0,,,data/s2.ont.fastq.gz,ont
s3,1,0,,,data/s3.hifi.fastq.gz,pacbio_hifi
```

```bash
nextflow run tnmquann/microcosm -r 2.1.0-beta.1 -profile singularity \
    --input samples.csv --outdir project_L --enable_readbase \
    --sourmash_database /db/gtdb-rs226-reps.k31.rocksdb --sourmash_taxonomy_csv /db/gtdb-rs226.lineages.csv \
    --yacht_database /db/yacht_rs226_k31.json --enable_rgi_bwt
```

| Step | Default | Options |
|:---|:---|:---|
| Quality control | NanoPlot, before and after preprocessing | `--skip_nanoplot`, `--nanoplot_args` |
| Adapters and filtering | fastplong: mean quality ≥ 7, length ≥ 200 bp | `--longread_min_quality`, `--longread_min_length`, `--fastplong_args`, `--skip_fastplong` |
| The same with other tools | off | `--longread_qc_tool chopper`: Porechop_ABI (ONT only) + chopper; `--skip_porechop_abi`, `--skip_chopper` |
| Host removal | hostile with minimap2 | `--hostile_reference` (needs `<index>.fa[.gz]` or `<index>.mmi`), `--hostile_index`, `--skip_hostile` |

> [!WARNING]
> **AMR genes from long reads are EXPERIMENTAL.** The MultiQC report shows only genes with ≥ 10 mapped reads and ≥ 60% average coverage.
> Set `--rgi_longread_min_reads` and/or `--rgi_longread_min_coverage` to change this; `--readbased_postprocess all|rgi_bwt` then also writes a
> filtered copy of the gene tables (`<prefix>_rgi_bwt_filtered/`) with the limits you set. The original tables always keep every gene.
> `--rgi_include_other_models` also reports mutation and rRNA models without checking the mutation (short reads too).

## Read-based analysis

### Profilers

| `--readbased_taxotools` | Runs | Outputs |
|:---|:---|:---|
| `microcosm` (default) | sourmash gather + YACHT | `Readbased_Analysis/Sourmash-YACHT/` |
| `sylph` | sylph profile per sample (paired or long reads, no merging) | `Readbased_Analysis/sylph/` |
| `microcosm,sylph` | both | both folders |

<details>
<summary><b>sylph options</b></summary>

| Parameter | Meaning |
|:---|:---|
| `--sylph_database` | sylph database(s) (`*.syldb` / `*.syl2db`), comma-separated for several |
| `--sylph_args` | extra `sylph profile` arguments |
| `--enable_sylphtax` | run `sylph-tax taxprof`; needs `--sylph_taxonomy` (one metadata file per database, comma-separated) |
| `--sylph_datatype` | `sequence_abundance` (default; share of reads, sylph runs with `--estimate-read-counts`) or `taxonomic_abundance` (share of genomes); fills the merged table and the phyloseq `otu_table.csv` |

With `--enable_sylphtax`, `Readbased_Analysis/sylph/` holds `profile/`, `sylphtax/*.sylphmpa`,
`<prefix>_sylphtax_<datatype>.tsv` and, with `--readbased_postprocess phyloseq|all`, `phyloseq/`.
</details>

<details>
<summary><b>Several sourmash databases, intermediate files</b></summary>

- Several databases: `--sourmash_database "db1.zip,db2.zip"` with one taxonomy each in `--sourmash_taxonomy_csv "tax1.csv,tax2.csv"`.
  Zip/sig databases can be combined, RocksDB indexes cannot. YACHT takes one database and is skipped in that case.
- `--enable_copymergedseqs`, `--enable_copysketch`, `--enable_copysketch_singles`, `--enable_copyintermediate`
  turn the publishing of merged reads, sketches and YACHT intermediate tables on or off.
- `--enable_singlesketch` processes each sample separately (microcosm branch only).
</details>

### Post-processing

| `--readbased_postprocess` | Writes to `Readbased_Analysis/Post_processing/` |
|:---|:---|
| `all` | everything below + `<prefix>_default/<prefix>.processed_microcosm.csv` |
| `phyloseq` | `<prefix>_phyloseq/{otu_table,tax_table,sample_data}.csv` |
| `taxburst` | `<prefix>_taxburst/*.taxburst.csv` |
| `rgi_bwt` | `<prefix>_rgi_bwt/`: the RGI bwt folders of all samples (needs `--enable_rgi_bwt`; also with sylph alone) |

- `<prefix>` is the last folder name of `--outdir`; with `--enable_singlesketch` outputs are per sample plus all-sample aggregates.
- With `--readbased_taxotools sylph` alone, `phyloseq` comes from sylph-tax (`Readbased_Analysis/sylph/phyloseq/`), `rgi_bwt` still
  collects the RGI bwt folders, and `taxburst` is not available (it draws the sourmash + YACHT result).
- Filters: `--readbased_postprocess_options` (default `--min_coverage 0.05`), e.g. `"--min_coverage 0.1 --use_average"`.
- Sequence or taxonomic abundance: `--microcosm_datatype` (microcosm, like `--sylph_datatype` for sylph) picks the value of the
  phyloseq `otu_table.csv`.

| `--microcosm_datatype` | phyloseq `otu_table.csv` holds |
|:---|:---|
| `sequence_abundance` (default) | `n_unique_kmers`: k-mer pseudo-counts of each genome's share of the reads (as before) |
| `taxonomic_abundance` | `f_taxonomic_at_rank`: each genome's share of the classified genomes (cells) |

  The processed CSV (`all`) always has both: `f_weighted_at_rank` (share of reads, unchanged) and the new
  `f_taxonomic_at_rank` = (`f_weighted_at_rank` / `match_genome_bp`), renormalised over the classified genomes of each
  sample, where `match_genome_bp` = `unique_intersect_bp` / `f_match` is the genome size estimated by sourmash. Large
  genomes (fungi) get a smaller taxonomic than sequence share. This is the same definition as sylph's taxonomic abundance
  ([Sun et al. 2021](https://doi.org/10.1038/s41592-021-01141-3)).

> [!NOTE]
> `taxonomic_abundance` / `f_taxonomic_at_rank` is the share of classified genomes only. Unclassified reads have no genome size, so there is no unclassified row/value in this result (empty in the processed CSV, absent from the phyloseq `otu_table.csv`), and values sum to 100% of the classified part. Use `sequence_abundance` / `f_weighted_at_rank` to see the unclassified fraction. `f_taxonomic_at_rank` is a proportion, not a count: the `taxonomic_abundance` phyloseq table is not suitable for count-based differential abundance tools (DESeq2, ANCOM-BC2, ALDEx2); use `sequence_abundance` (k-mer pseudo-counts) for those.

### YACHT representatives

YACHT confirms which genomes are present; sourmash gather says how much of the reads each genome explains. Rows are
matched by genome name. When gather picks a genome that YACHT removed from its database (closer than `ani_thresh` to a
genome it kept), microcosm compares that genome with every genome YACHT reported for the same sample (max containment
ANI of their sketches, from the YACHT database's `intermediate_files/signatures/`). A YACHT genome at ANI ≥ `ani_thresh`
(read from the `--yacht_database` config JSON, i.e. the threshold your YACHT database was trained with) is its **representative**: YACHT cannot tell the two apart, so the gather genome
gets the representative's YACHT decision (`p_vals`, confidences, `min_coverage` levels) and keeps its own name, lineage and
abundance. If several qualify, the one YACHT called at the highest `min_coverage` wins (then the highest ANI).
Before 2.0.1 these genomes had no YACHT decision and their reads were reported as unclassified.

| Column (in `merged_sourmash_yacht.csv`, the `removeuncl` tables and the processed CSV) | Meaning |
|:---|:---|
| `yacht_match` | `exact` (same genome in YACHT), `representative` (decision taken from a YACHT genome at ANI ≥ `ani_thresh`), `none` (no YACHT decision: dropped by `--min_coverage`); empty on YACHT-only and unclassified rows |
| `yacht_representative` | name of the representative YACHT genome |
| `yacht_representative_ani` | max containment ANI between the two genomes |

`PROCESS_READBASED_RESULTS` logs, per sample, the share of gather weight in each class and warns when `none` is above
5 %. With a gather database equal to the YACHT database every row is `exact` and the results do not change. The ANI
threshold can be changed for `PROCESS_READBASED_RESULTS` / `PROCESS_READBASED_RESULTS_SINGLESKETCH` with
`ext.py_args_script4` / `ext.py_args` `--representative_min_ani <value>` in a custom config. Keeping the database's own
`ani_thresh` is recommended: below it, YACHT can tell the genomes apart, and borrowing its decision may add false
positives (the YACHT paper recommends 0.995; [Koslicki et al. 2024](https://doi.org/10.1093/bioinformatics/btae047)).

### MultiQC

The microcosm and sylph abundance plots show the value chosen with `--microcosm_datatype` / `--sylph_datatype`:
`sequence_abundance` = share of reads (with an Unclassified bar; sylph with `--estimate-read-counts` reports estimated
reads, with a counts/percent switch), `taxonomic_abundance` = share of the classified genomes. The sylph-tax plot (one tab
per rank) replaces MultiQC's own sylph-tax module, which always shows `relative_abundance`.

## Assembly-based analysis

Without `--enable_readbase`, microcosm assembles, maps, bins and characterises the genomes:

| Step | Default | Change with |
|:---|:---|:---|
| Assembly | MEGAHIT **and** metaSPAdes | `--skip_megahit`, `--skip_spades` |
| Read mapping (once, shared by contig coverage and binning) | Bowtie2 | `--binprepare_mappertool bwamem2` |
| Contig annotation | Pyrodigal | `--annotation_tool prokka` |
| Binning | MetaBAT2 2.18, MaxBin2 2.2.7, COMEBin 1.1.0, SemiBin2 2.6.2 (CONCOCT 1.1.0 and VAMB 5.0.4 off by default) | binner switches ([Parameters](https://github.com/tnmquann/microcosm/wiki/Parameters#binning-options)) |
| Refinement | Binette 1.4.1 | `--refine_tool dastool` (DAS Tool 1.1.7) |
| Bin QC | CheckM2 | `--binqc_tool checkm2,checkm,busco`, `--run_gunc` |
| Bin annotation | Prokka | `--bin_annotation_tool bakta` |
| Bin classification | sourmash | `--bin_classifier gtdbtk --gtdbtk_db <R226>` |

The sorted BAM is saved once in `Binning/mapping/sorted_bam/` (`--save_assembly_mapped_reads`). Every step has a
`--skip_<step>` switch; see [Parameters](https://github.com/tnmquann/microcosm/wiki/Parameters).

## Bacterial genome analysis

Bins of an assembly run (`--enable_bacterial_downstream`) or your own genomes (`--genome_input`) go through:

```text
genome ─► lineage (given, or sourmash / GTDB-Tk) ─► d__Bacteria? ─► general typing + AMR ─► Klebsiella / Salmonella typing
                                                       └─ no ─► routing/excluded_genomes.tsv or unresolved_genomes.tsv
```

| Genome | Tools |
|:---|:---|
| **Every bacterium** | MLST, VirulenceFinder, PlasmidFinder · AMRFinderPlus (`--organism` from the lineage), ABRicate, RGI, ResFinder + PointFinder + DisinFinder, DeepARG → hAMRonization → ARGnorm |
| ***Klebsiella*, *Raoultella*, *Escherichia*** | + Kleborate v3 (`kpsc`, `kosc` or `escherichia` preset from the lineage) |
| ***Salmonella*** | + SISTR, SeqSero2; serovar **Typhi** → Mykrobe + GenoTyphi; **Paratyphi A** → Paratype |

<details>
<summary><b>Classification with GTDB-Tk</b></summary>

`--bin_classifier gtdbtk --gtdbtk_db /path/to/release226` runs GTDB-Tk 2.5.2 `classify_wf` (one call per sample,
results in `Taxonomy/GTDB-Tk/`) instead of sourmash. Its summaries are converted to the sourmash table, so routing,
decision table and MultiQC work unchanged. "Unclassified Bacteria" is routed as `d__Bacteria`; genomes GTDB-Tk cannot
place are listed as unresolved with GTDB-Tk's reason. GTDB-Tk needs 64-128 GB of memory (`--gtdbtk_pplacer_cpus`,
`--gtdbtk_pplacer_scratch`, `--gtdbtk_args`).
</details>

<details>
<summary><b>Databases</b>: all optional, downloaded and saved when not given</summary>

| Tool | Parameter | Saved to (`--save_<tool>_db`, default `true`) |
|:---|:---|:---|
| AMRFinderPlus | `--amrfinderplus_db` | `Databases/AMRFinderPlus/` |
| RGI (CARD, shared with RGI bwt) | `--rgi_preparecarddb_dir` | `Databases/RGI/` |
| ResFinder / PointFinder / DisinFinder | `--resfinder_db`, `--pointfinder_db`, `--disinfinder_db` | `Databases/ResFinder/` |
| DeepARG | `--deeparg_db` | `Databases/DeepARG/` |
| VirulenceFinder | `--virulencefinder_db` | `Databases/VirulenceFinder/` |
| Paratype | `--paratype_bundle` | `Databases/ParaType/` |
| PlasmidFinder, ABRicate, MLST, Kleborate, SISTR, SeqSero2, Mykrobe | bundled in the containers | - |

Nothing is downloaded when no bacterial genome reaches the analysis. Pinned revisions: `--resfinder_db_revision`,
`--virulencefinder_db_revision`, `--paratype_revision`.
</details>

<details>
<summary><b>Customising the steps</b></summary>

| What | How |
|:---|:---|
| Turn a tool off | `--skip_mlst`, `--skip_virulencefinder`, `--skip_plasmidfinder`, `--skip_kleborate`, `--skip_sistr`, `--skip_seqsero2`, `--skip_genotyphi`, `--skip_paratype`, `--skip_amrfinderplus`, `--skip_abricate`, `--skip_rgi`, `--skip_resfinder`, `--skip_deeparg`, `--skip_argnorm` |
| Tool options | `--<tool>_args`; defaults are part of the value: `amrfinderplus_args='--plus'`, `resfinder_args='--acquired --disinfectant'`, `rgi_main_args='--clean -g PYRODIGAL'`, `seqsero2_args='-m k -t 4'` |
| Lineage rules | `--kleborate_preset_map`, `--amrfinderplus_organism_map` (TSV; first matching `lineage_pattern` wins; GTDB suffixes such as `_A` ignored) |
| Per-lineage steps | `--bacterial_decision_table`: `lineage_pattern` (any GTDB rank) + `y`/`n` per step + optional `<tool>_args`, `amrfinderplus_organism`, `resfinder_species`; the most specific row wins, `--skip_<tool>` always wins. Example: `assets/bacterial_decision_table_example.tsv` |
| Other | `--deeparg_model SS\|LS`, `--abricate_db_id`, `--virulencefinder_min_coverage`, `--virulencefinder_min_identity` |

SISTR alone routes *Salmonella* follow-up, so `--skip_sistr` also stops GenoTyphi and Paratype.
</details>

Results: `Bacterial_Analysis/`, one folder per tool, one file per genome and one `summary/<prefix>_<tool>.tsv` per
tool ([tree](#output-structure)).

## MultiQC report

`MultiQC/<prefix>_multiqc_report.html`: one report for the whole run; a section appears only when its tool ran.

| Part | Sections |
|:---|:---|
| **Reads** | FastQC (raw, after host removal), fastp, hostile |
| **Read-based profiles** | microcosm top taxa (tab per rank; needs `--readbased_postprocess all`), sylph profile, sylph-tax, RGI bwt (table + AMR gene families) |
| **Assemblies and contigs** | QUAST, Bowtie2, contig summary (SeqKit + coverage), Pyrodigal or Prokka, geNomad, Tiara, skani |
| **Bins** | Tiara domains, QUAST, assembly_stats, CheckM2, CheckM, BUSCO, GUNC, Prokka / Bakta, GTDB-Tk or sourmash, bin taxonomy and summary |
| **Bacterial genomes** | overview (species, MLST, serovar, AMR genes per tool), Kleborate, *Salmonella* typing, RGI main |
| **Run** | parameters that differ from the defaults, software versions |

| Option | Effect |
|:---|:---|
| `--skip_multiqc` | no report |
| `--multiqc_config`, `--multiqc_extra_config` | applied after the default `assets/multiqc_config.yml` |
| `--multiqc_logo` | your logo (light and dark mode) |
| `--multiqc_replace_names`, `--multiqc_sample_names` | rename samples (TSV) |

Every tool version used in the run is listed in `pipeline_info/microcosm_software_versions.yml`.

## Output structure

<details>
<summary><b>Read-based</b></summary>

```text
outdir/
├── Databases/
│   └── RGI/
├── Preprocess/
│   ├── Merged_sequences/
│   └── QC/
│       ├── Raw_reads/
│       ├── Remove_HostGenome/
│       └── Trimming/
├── Remove_HostGenome/
├── Trimming/
├── Readbased_Analysis/
│   ├── rgi_bwt/
│   ├── Post_processing/
│   │   ├── <batch-prefix>_default/
│   │   ├── <batch-prefix>_phyloseq/
│   │   ├── <batch-prefix>_taxburst/
│   │   ├── <batch-prefix>_rgi_bwt/
│   │   └── <sample_id>/
│   │       ├── default/
│   │       ├── phyloseq/
│   │       ├── taxburst/
│   │       └── rgi_bwt/
│   ├── sylph/                  (--readbased_taxotools sylph)
│   │   ├── profile/  sylphtax/  phyloseq/
│   │   └── <batch-prefix>_sylphtax_<datatype>.tsv
│   └── Sourmash-YACHT/
│       ├── final_results/
│       ├── fastmultigather/
│       ├── reads_collected/
│       ├── sketches/
│       │   ├── single_sketches/
│       │   └── batch.batch.manysketch.zip
│       ├── taxannotate/
│       ├── taxmetagenome/
│       └── yacht_results/
```
</details>

<details>
<summary><b>Assembly-based</b></summary>

```text
outdir/
├── Databases/
│   ├── genomad/
│   ├── Bakta/
│   ├── CheckM/
│   ├── CheckM2/
│   ├── GUNC/
│   ├── BUSCO/
│   ├── AMRFinderPlus/   # bacterial downstream downloads (--save_<tool>_db)
│   ├── RGI/
│   ├── ResFinder/
│   ├── DeepARG/
│   ├── VirulenceFinder/
│   └── ParaType/
├── Preprocess/
│   ├── Merged_sequences/
│   └── QC/
│       ├── Raw_reads/
│       ├── Remove_HostGenome/
│       └── Trimming/
├── Remove_HostGenome/
├── Trimming/
├── Assembly/
│   ├── MEGAHIT/
│   ├── SPAdes/
│   │   └── <sample>/   # contigs, scaffolds, graphs, paths, log, params.txt
│   ├── QC-MEGAHIT/     # MetaQUAST, one folder per sample
│   └── QC-SPAdes/
├── Binning/
│   ├── Annotation/
│   │   ├── Prokka/
│   │   └── Bakta/
│   ├── Binette/
│   ├── DASTool/
│   ├── COMEBin/
│   ├── MaxBin2/
│   ├── MetaBAT2/
│   ├── SemiBin2/
│   ├── CONCOCT/
│   ├── VAMB/
│   ├── depths/
│   ├── mapping/
│   └── QC/
│       ├── AssemblyStats/
│       ├── CheckM/
│       ├── CheckM2/
│       ├── QUAST/
│       ├── GUNC/
│       └── BUSCO/
├── ContigsAnalysis/
│   ├── annotation/
│   │   ├── Prokka/
│   │   └── pyrodigal/
│   ├── contig_stats/
│   ├── coverage/
│   ├── genomad/
│   └── skani/
├── Taxonomy/
│   ├── sourmash/
│   ├── GTDB-Tk/         (--bin_classifier gtdbtk)
│   └── Tiara/
├── Bacterial_Analysis/  (--genome_input or --enable_bacterial_downstream; see above)
├── MultiQC/
└── pipeline_info/
```
</details>

<details>
<summary><b>Bacterial genome analysis</b></summary>

```text
Bacterial_Analysis/
├── routing/          bacterial_routing_manifest.tsv, excluded_genomes.tsv, unresolved_genomes.tsv
├── amr/
│   ├── amrfinderplus/ abricate/ rgi/ resfinder/ deeparg/
│   ├── hamronization/          <genome_id>.<tool>_hamronized.tsv
│   ├── argnorm/                <genome_id>.<tool>_hamronized_argnorm.tsv
│   ├── hamronization_summary/  amr_summary.tsv, amr_summary_argnorm.tsv
│   └── summary/                <prefix>_{amrfinderplus,abricate,rgi,resfinder,pointfinder,disinfinder,deeparg}.tsv
├── general_typing/
│   ├── mlst/ virulencefinder/ plasmidfinder/
│   └── summary/                <prefix>_{mlst,virulencefinder,plasmidfinder}.tsv
├── klebsiella/
│   ├── kleborate/
│   └── summary/                <prefix>_kleborate.tsv
└── salmonella/
    ├── sistr/ seqsero2/ genotyphi/ paratype/ routing/
    └── summary/                <prefix>_{sistr,seqsero2,genotyphi,paratype,salmonella_typing}.tsv
```

Each `summary/` table stacks the per-genome tables of one tool, with `genome_id` first.
</details>

What every file contains: [Outputs](https://github.com/tnmquann/microcosm/wiki/Outputs).

## Upgrading from metaflow 1.x

| Before (1.x) | Now (2.0.0) |
|:---|:---|
| Nextflow ≥ 25.04 | Nextflow **≥ 26.04** |
| `tnmquann/metaflow` | `tnmquann/microcosm` (old links redirect) |
| processes `METAFLOW:...` | `MICROCOSM:...` (update custom configs; `-resume` does not reuse 1.x tasks) |
| `<prefix>.processed_metaflow.csv` | `<prefix>.processed_microcosm.csv` (`--input_format raw_microcosm`) |
| `--postprocess_options` | `--readbased_postprocess_options` (default `--min_coverage 0.05`) |
| `*_max_cpu`, `*_max_mem`, `*_max_time` | `--max_cpus`, `--max_memory`, `--max_time` (`resourceLimits`) |
| `Assembly/Bacterial_Analysis/` | `Bacterial_Analysis/` |
| two read mappings, `ContigsAnalysis/mapped_reads/` | one mapping (`--binprepare_mappertool`), `Binning/mapping/sorted_bam/` |

Failed tasks are retried up to 3 times with more resources.

## Author
*   Ton Ngoc Minh Quan
*   Mai Thu Si Nguyen

## Citation

If you use this pipeline, please cite:
> Minh-Quan T.N., Nguyen M.T.S. (2025). microcosm: A Nextflow pipeline for comprehensive analysis of short-read metagenomic data using sourmash and YACHT.

## Acknowledgements

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/master/LICENSE). We gratefully acknowledge the nf-core community for their tooling, framework, and support, which have been essential to the development of this pipeline.

> The nf-core framework for community-curated bioinformatics pipelines.  
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.  
> *Nat Biotechnol.* 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://doi.org/10.1038/s41587-020-0439-x).

> Empowering bioinformatics communities with Nextflow and nf-core.  
> Langer, B.E., Amaral, A., Baudement, M.O., Bonath, F. et al.  
> *Genome Biol.* 26, 228 (2025). doi: [10.1186/s13059-025-03673-9](https://doi.org/10.1186/s13059-025-03673-9)
