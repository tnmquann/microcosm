# Changelog

## Unreleased

### Fixed

- **Bakta failed on every bin when the pipeline downloaded its database** (`--bin_annotation_tool bakta` without `--annotation_bakta_db`): the database was downloaded with Bakta 1.11.4 and used with 1.12.0, whose AMRFinderPlus rejects the older AMR database. Both steps now use Bakta 1.12.0. A database that an earlier run saved in `<outdir>/Databases/Bakta/` has the same problem: download it again. In 2.0.2 and 2.1.0-beta.1, pass a database made for Bakta 1.12 with `--annotation_bakta_db`.

## 2.1.0-beta.1 - 2026-12-24 (pre-release)

Beta release: **long reads (Oxford Nanopore, PacBio HiFi) in read-based profiling**. Requires Nextflow ≥ 26.04. The stable release is still 2.0.2. Assembly and binning of long reads, and samples with both short and long reads, are not supported yet.

### Long reads

- **Input**: the CSV column `long_reads` (one gzipped FASTQ per row) is now read, with a new optional column `long_reads_platform`: `ont` (default) or `pacbio_hifi`. Short-read and long-read samples can be in the same CSV. A row with both read types stops the run with a clear message, and so do long reads without `--enable_readbase`.
- **Preprocessing**: NanoPlot (in place of FastQC), then fastplong, then host removal with hostile (minimap2), then NanoPlot again. fastplong trims adapters and drops reads below mean quality 7 or shorter than 200 bp. The length limit is low on purpose: clinical samples can hold many reads below 500 bp.
- **`--longread_qc_tool chopper`** uses Porechop_ABI (adapters, ONT samples only) and chopper with the same two thresholds instead of fastplong.
- **Host removal** builds one minimap2 index per run and platform (preset `map-ont` or `map-hifi`) from `<index>.fa[.gz]` in `--hostile_reference`, or uses an existing `<index>.mmi`. Without `--hostile_reference` the index is downloaded and kept in `Databases/hostile_longread/`. About 13 GB of memory are needed for the human genome.
- **Profiling**: sourmash + YACHT, sylph (`-r`) and sylph-tax run as for short reads.
- **AMR genes on long reads (EXPERIMENTAL)**: RGI 6.0.5 reads a single FASTQ as interleaved pairs, so long reads go through `bin/py_scripts/read_based/rgi_bwt_longread.py`, which runs KMA single-end with `--rgi_kma_longread_args` (ONT, default `-bcNano`) or `--rgi_kma_hifi_args` (HiFi). The single-end change comes from the `--kma_ont` option of [edwardbirdlab/rgi](https://github.com/edwardbirdlab/rgi). Only `--rgi_aligner kma` works with long reads.
- **Filter for long-read AMR genes**: the MultiQC report has its own long-read section with a red EXPERIMENTAL box and shows only genes with at least 10 mapped reads and 60% average coverage. `--rgi_longread_min_reads` and `--rgi_longread_min_coverage` change these limits. When you set one or both, `--readbased_postprocess all|rgi_bwt` also writes a filtered copy of the long-read gene tables, `Post_processing/<prefix>_rgi_bwt_filtered/`, using only the limits you set. The original tables always keep every gene.

### Fixed (short reads too)

- **Parameters in a `-c` config file were ignored without a message.** 85 parameters were read before the `-c` file, so their default was used: `save_*`, `enable_copy*`, and tool settings such as `rgi_include_other_models`, `annotation_bakta_*`, `annotation_prokka_*`, `min_contig_size` or `genomad_splits`. They now work the same on the command line, in `-params-file` and in `-c`. **If you set such a parameter in a `-c` file, results of 2.0.2 and earlier used the default, and this version can give different results.** `--outdir`, `--publish_dir_mode`, `--max_cpus`, `--max_memory` and `--max_time` must still be given on the command line or in `-params-file`.
- **One sample without any known genome stopped the whole run** in sylph-tax (`mv: cannot stat '*.sylphmpa'`) and in YACHT (`Multisearch file is empty`), for example a low-depth sample. These samples are now skipped in that step with a warning that names them.
- **RGI bwt wrote into the CARD database folder.** A missing or incomplete aligner index was built inside `--rgi_preparecarddb_dir`, by all samples at the same time. The database is now only read, and a missing index is built once per run in the work folder.
- `--hostile_index` was ignored with `--hostile_reference` (`--hostile_ref_name` had its own default), and when the index was downloaded the name was always `human-t2t-hla`.
- `--enable_singlesketch` ignored `--sourmash_profile`, `--sourmash_ksize` and `--sourmash_thresholdbp`. With the defaults, sketches now hold k=31 and k=51 as in batch mode (before: also k=21); results at k=31 do not change.
- A failing hostile task could pass with truncated reads, because its exit status was hidden by a pipe.

### Added

- `--longread_qc_tool`, `--longread_min_quality`, `--longread_min_length`, `--fastplong_args`, `--porechop_abi_args`, `--chopper_args`, `--nanoplot_args`.
- `--skip_nanoplot`, `--skip_fastplong`, `--skip_porechop_abi`, `--skip_chopper`, and `--skip_hostile` (short and long reads).
- `--rgi_kma_longread_args`, `--rgi_kma_hifi_args`, `--rgi_longread_min_reads`, `--rgi_longread_min_coverage`.
- Small ONT and HiFi test data in `test_data/longreads/`, and nf-tests for long reads (`nf-test.config`, `tests/`).

### Changed

- Without `--hostile_reference`, short-read runs download only the Bowtie2 index (before: also the minimap2 index, which they did not use).

| New tool | Version |
|:---|:---|
| NanoPlot | 1.48.0 |
| fastplong | 0.4.1 |
| Porechop_ABI | 0.5.0 |
| chopper | 0.14.1 |

**Full changelog**: [2.0.2...2.1.0-beta.1](https://github.com/tnmquann/microcosm/compare/2.0.2...2.1.0-beta.1)

## 2.0.2 - 2026-12-17

Patch release for the genome-resolved path ([#96](https://github.com/tnmquann/microcosm/issues/96)). Requires Nextflow ≥ 26.04. Binning and bin refinement tools are updated, seven parameters are added, and SPAdes files now get one folder per sample.

> **Re-released on 2026-12-20.** The first 2.0.2 (2026-12-17) lost or mislabelled some bins after binning, as 2.0.1 did; see "Bins lost after binning" below. The version number is unchanged, so a copy you already downloaded stays on the old code until you run `nextflow drop tnmquann/microcosm && nextflow pull tnmquann/microcosm -r 2.0.2`. Without `nextflow drop`, Nextflow refuses to replace a tag it already has (`REJECTED`) and keeps the old code.

### Fixed: bins lost after binning

These bugs are in 2.0.1 and in the first 2.0.2. Most gave no error message. Check results that used VAMB, `--bin_domain_classification` or DAS Tool with those versions.

- **CheckM stopped on VAMB bins** (exit 1, no bins found). VAMB names its bins `.fna.gz`, the other binners `.fa.gz`, and CheckM looked only for `.fa`. VAMB bins were also missing from the merged GUNC + CheckM table and from the Tiara table. VAMB bins are now renamed to `.fa.gz` right after binning, and the run stops with a clear message if a bin with any other extension gets past that step.
- **Every raw bin had the domain `unclassified`** in the pipeline's internal records with `--bin_domain_classification`, because the Tiara step returned only uncompressed bins. Raw bins now carry their real domain. The domain is a label: bins of every domain still go on to bin QC, annotation and classification.
- **Bins with similar names were mixed up in the Tiara step**: handling bin `.1` also took bins `.10`, `.11`, and so on, which could then get the domain of bin `.1`. Names are now matched exactly.
- **`Binning/Tiara/tiara_summary.tsv` held only half of the bins** with `--postbinning_input both`: the raw-bin and refined-bin tables had the same file name and one replaced the other. There is now one table with both.
- **DAS Tool bins lost their bin number in the assembly statistics** (`Binning/QC/AssemblyStats/`): `...-s1.23` was written as `...-s1` for every bin of a sample.
- **Bin refinement stopped on single contigs kept as MetaBAT2 bins** (`<bin set>.unbinned.<N>.fa.gz`); the step that renames bins before refinement now accepts them, and VAMB bins too.
- **MultiQC bin plots drew one bar per bin instead of one per bin set** for CONCOCT and Binette bins.
- The sourmash bin manifest now also finds `.fna` and `.fas` files when it is given a folder.
- Files are passed to each step in a fixed order (by name), so summary tables keep the same row order between runs, and the Tiara step for raw bins no longer reruns on `-resume` because another binner finished first.

### Fixed

- **GUNC database download failed** with `--run_gunc` and no `--gunc_db`: GUNC 1.1.0 rejects the database names `progenomes` and `gtdb` (`DB progenomes unknown`). `--gunc_database_type` now takes GUNC's own names `progenomes_2.1` (default), `progenomes_3`, `gtdb_95` and `gtdb_214`. The old values still work: `progenomes` becomes `progenomes_2.1` and `gtdb` becomes `gtdb_95`, with a warning. Runs that pass `--gunc_db` are unchanged.
- **COMEBin produced no bins on samples dominated by one genome.** COMEBin's marker gene step found no seed contigs (all single-copy markers in one copy), so clustering stopped (exit 3). With the new `--comebin_seed_fallback` (default on), the two longest contigs become the seeds, a warning is logged, and COMEBin finishes with its usual bins (≥ 200 kb). COMEBin 1.1.0 also lowers its batch size on its own for small assemblies, which crashed 1.0.4 (fewer than 1024 contigs longer than 1000 bp). A COMEBin run that ends without any bin ≥ 200 kb now finishes with no bins instead of failing. Assemblies with 100 or fewer contigs longer than 1000 bp still stop inside COMEBin (`max_edges` check); as in 2.0.1, that error is ignored and the other binners carry on.
- **VAMB wrote every cluster as a bin** (`--minfasta 1`): up to tens of thousands of bins per sample, almost all below 200 kb, all sent through refinement and bin QC. VAMB now writes only bins ≥ 200 kb, like MetaBAT2, SemiBin2 and COMEBin; change this with `--vamb_minfasta`. The updated module also fixes the bin rename loop that failed (`mv: can't rename`) on samples with thousands of bins.
- **SemiBin2 failed on samples without bins**; it now finishes with no bins.
- **CONCOCT used 25 CPUs for each of its five steps**, though only the clustering step is multi-threaded. The four single-threaded steps now get 1 CPU and 8 GB.
- `-stub-run` with every binner, both refiners and Tiara now completes (stubs added or fixed for CONCOCT cut-up, Tiara bin classification, sourmash bin sketching, and the binning helper modules).

### Tool versions

| Tool | 2.0.1 | 2.0.2 |
|:---|:---|:---|
| MetaBAT2 (binning and depths) | 2.17 (depths: 2.15) | 2.18 |
| MaxBin2 | 2.2.7 | 2.2.7 |
| CONCOCT | 1.1.0 | 1.1.0 (new container) |
| COMEBin | 1.0.4 | 1.1.0 |
| SemiBin2 | 2.2.1 | 2.6.2 |
| VAMB | 5.0.4 | 5.0.4 (updated module) |
| DAS Tool | 1.1.7 | 1.1.7 |
| Binette | 1.2.1 (local module) | 1.4.1 (nf-core module) |
| pigz (new, SPAdes graph files) | - | 2.8 |

`split_fasta.py` (unbinned contigs) now uses the Python standard library only, so its container no longer needs Biopython or pandas; output files are unchanged.

### Added

- `--gunc_database_type` values `progenomes_2.1`, `progenomes_3`, `gtdb_95`, `gtdb_214` (see Fixed).
- `--vamb_minfasta` (default `200000`): minimum VAMB bin size (bp) written as FASTA.
- `--comebin_seed_fallback` (default `true`): seed COMEBin with the two longest contigs when its marker gene step finds none.
- `--comebin_save_embeddings` (default `false`): publish COMEBin's `embeddings.npy`, `covembeddings.npy` and `embedding_ids.txt` to `Binning/COMEBin/embeddings/`.
- `--concoct_chunksize` (default `10000`), `--concoct_overlap` (default `0`), `--concoct_merge_last` (default `true`): CONCOCT contig cut-up settings (`cut_up_fasta.py -c/-o/--merge_last`); the defaults are the values used before. The run stops early if the overlap is not smaller than the chunk size.
- `--save_spades_graph` (default `true`): also publish `assembly_graph_after_simplification.gfa.gz`, `contigs.paths.gz` and `scaffolds.paths.gz` for each SPAdes assembly. They are gzipped in a separate task, so SPAdes itself is not rerun.
- **GPU opt-in for COMEBin, SemiBin2 and VAMB**: these processes carry the label `process_gpu`, which requests no GPU by default. To use one, add `-profile <engine>,gpu` and a config with `process { withLabel: process_gpu { accelerator = 1 } }`. The tools then run on CUDA and their GPU images are used.

### Changed

- **SPAdes output layout**: files are published to `Assembly/SPAdes/<sample>/` instead of one shared `Assembly/SPAdes/` folder; `params.txt` is now kept too. File names are unchanged (`SPAdes-<sample>.contigs.fa.gz`, ...).
- **Assembly QC folders moved out of the assembler folders**: MetaQUAST results are published to `Assembly/QC-MEGAHIT/<sample>/` and `Assembly/QC-SPAdes/<sample>/` (before: `Assembly/MEGAHIT/QC/` and `Assembly/SPAdes/QC/`).
- **Binette bin names** follow the DAS Tool pattern: `<assembler>-BinetteRefined-<sample>_bin<N>.fa` (before: `<assembler>-Binette-<sample>-Refined-<Binette bin name>.fa`). Binette statistics are `Binning/Binette/stats/<assembler>-Binette-<sample>_final_bins_quality_reports.tsv` and `_final_contig_to_bin.tsv`, plus the input bin quality reports in `<assembler>-Binette-<sample>_input_bins_quality_reports/`. Binette 1.4 writes no log file, so `Binning/Binette/logs/` is gone.
- **VAMB bins are published as `.fa.gz`** (before: `.fna.gz`), in the same folder: `Binning/VAMB/bins/<assembler>-VAMB-<sample>/bins/<assembler>-VAMB-<sample>.<N>.fa.gz`. Names made from the file name change with it: BUSCO folders, annotation files (`<bin>.fa.bakta.*`, `<bin>.fa.prokka.*`), and VAMB rows in the QUAST, BUSCO, CheckM2 and GUNC tables. With `--bin_classifier gtdbtk`, VAMB bins are now classified together with the other raw bins instead of in a separate `_fna_gz` output.
- SemiBin2 logs are published to `Binning/SemiBin2/logs/<assembler>-SemiBin2-<sample>.log`.
- COMEBin, SemiBin2 and VAMB report CUDA in the software versions only when a GPU is used.

### Resuming a 2.0.1 run

`-resume` keeps the work that did not change: read preprocessing, MEGAHIT and SPAdes assemblies (checked), read mapping and contig analysis. Everything from contig depths onwards reruns, because MetaBAT2's depth tool and all binners have new containers or scripts: binning, refinement, bin QC, bin annotation and bin classification. `GUNC_DOWNLOADDB` reruns once (new database name) when `--gunc_db` is not given.

### Resuming a run of the first 2.0.2

All binners stay cached, VAMB and MaxBin2 included; only the short step that renames their bins runs again. These steps rerun:

- bin refinement (DAS Tool or Binette) and everything on refined bins;
- bin QC and annotation of VAMB and MaxBin2 bins, whose files are new;
- assembly statistics and sourmash classification of all bins;
- the Tiara step for bins, and, with `--bin_domain_classification`, annotation of raw bins (their domain is now known);
- the summary tables and the MultiQC report.

MultiQC reruns on every `-resume`, because its report names the run.

**Full changelog**: [2.0.1...2.0.2](https://github.com/tnmquann/microcosm/compare/2.0.1...2.0.2)

## 2.0.1 - 2026-12-03

Patch release. Requires Nextflow ≥ 26.04. No new pipeline parameters; outputs gain three audit columns.

### Fixed

- **Gather matches to genomes removed by YACHT's ANI dereplication were reported as unclassified.** YACHT keeps one genome per group closer than the database's `ani_thresh` (set by the user at `yacht train`; 0.995 in our GTDB databases), while the sourmash gather database is often the full genome set (GTDB R226 full: 732,475 genomes for gather, 311,640 in YACHT). Gather then picks genomes YACHT never saw; the name-based merge left them without a YACHT decision, so `--min_coverage` dropped them and their reads went to `unclassified`. Now each such genome is compared with the genomes YACHT reported for the same sample (max containment ANI of the sketches in the YACHT database's `intermediate_files/signatures/`, read with the Python standard library and cached); a YACHT genome at ANI ≥ the database's `ani_thresh` (read from the `--yacht_database` JSON, not a fixed value) is its representative and its YACHT decision is used (the one YACHT called at the highest `min_coverage`). Name, lineage and abundance stay the gather genome's; `f_weighted_at_rank`, `f_taxonomic_at_rank` and `match_genome_bp` formulas are unchanged, and rows that already matched by name keep identical values. This covers both the batch (`PROCESS_READBASED_RESULTS`) and the single-sample (`--enable_singlesketch`, `PROCESS_READBASED_RESULTS_SINGLESKETCH`) paths; both now receive `--yacht_database` (module-managed `--yacht_config`). Missing or unreadable YACHT files fall back to the old behaviour with a warning.
- **`--enable_singlesketch` with `--readbased_postprocess` failed** in the all-sample aggregate (`MERGE_READBASED_POSTPROCESS_INPUTS`): the container has no `find`, and its `versions.yml` heredoc never closed.
- **MultiQC abundance plots ignored `--microcosm_datatype` / `--sylph_datatype`.** The microcosm plot always showed the sequence share and the sylph / sylph-tax plots always the taxonomic share. They now show the chosen value (`sequence_abundance`: share of reads with Unclassified, or estimated reads with a counts/percent switch when sylph ran with `--estimate-read-counts`; `taxonomic_abundance`: share of classified genomes) and name it in the title and axis. The sylph-tax plot (a tab per rank) replaces MultiQC's sylphtax module, which can only show `relative_abundance`.

### Added

- Audit columns `yacht_match` (`exact` | `representative` | `none`), `yacht_representative` and `yacht_representative_ani` in `merged_sourmash_yacht.csv`, the `*_removeuncl*` tables and (appended last) the processed CSV, plus a per-sample log line with the share of gather weight in each class (WARNING above 5 % `none`). See [YACHT representatives](https://github.com/tnmquann/microcosm#yacht-representatives).
- `--representative_min_ani` for `merged_yacht_sourmash.py` / `process_singlesketch_results.py` (custom config via `ext.py_args_script4` / `ext.py_args`; default: the YACHT database's `ani_thresh`).

### Changed

- `post_processing.py --min_coverage`: a gather row is kept when its `file_name` (the `min_coverage` levels at which YACHT called the genome present) contains the requested level; it no longer also needs a non-empty `relative_abundance` (the merge-time sourmash share, which no post-processing formula uses: `f_weighted_at_rank` is recomputed from `unique_intersect_bp`, `median_abund` and `total_weighted_hashes`). Pipeline results do not change (gather rows always carry it); externally merged tables are no longer dropped for that column alone.
- Docs: build the sourmash gather database from the same genomes as the YACHT database, or expect representatives.

**Full changelog**: [2.0.0...2.0.1](https://github.com/tnmquann/microcosm/compare/2.0.0...2.0.1)

## 2.0.0 - 2026-11-20

First release under the name **microcosm** (formerly **metaflow**; the GitHub repository moved from
`tnmquann/metaflow` to `tnmquann/microcosm`, old links redirect). Requires **Nextflow ≥ 26.04** (strict syntax).

### Breaking changes

- **Rename metaflow → microcosm.** The main workflow is `workflow/microcosm.nf` and every process is now named
  `MICROCOSM:...` instead of `METAFLOW:...`: update custom configs that select processes by their full name, and expect
  `-resume` not to reuse tasks of runs made with 1.x.
- **Read-based output file renamed:** `<prefix>.processed_metaflow.csv` → `<prefix>.processed_microcosm.csv`;
  `post_processing.py --input_format raw_metaflow` → `raw_microcosm`.
- **Nextflow 26.04 strict syntax** ([#83](https://github.com/tnmquann/microcosm/issues/83)): the pipeline needs
  Nextflow ≥ 26.04; the custom `check_max` helper is replaced by native `resourceLimits` (set limits with
  `process.resourceLimits` in a custom config).
- `--postprocess_options` is renamed `--readbased_postprocess_options` and now defaults to `--min_coverage 0.05`.

### Added

#### Read-based analysis ([#84](https://github.com/tnmquann/microcosm/issues/84))
- **Post-processing modes** `--readbased_postprocess all|phyloseq|taxburst|rgi_bwt` for batch and single-sketch runs,
  published below `Readbased_Analysis/Post_processing/` (`<batch-prefix>_<mode>/` in batch mode, `<sample_id>/<mode>/`
  plus all-sample aggregates in single-sketch mode). `all` also writes the standard processed CSV; RGI-BWT results are
  included when `--enable_rgi_bwt` is set (otherwise a warning, and the other modes continue).
  `rgi_bwt` (and the RGI part of `all`) also runs with sylph alone; `taxburst` needs the sourmash + YACHT result.
- `--readbased_postprocess_options`: extra `post_processing.py` options, tokenized safely (module-managed arguments
  cannot be overridden); directory input accepts both `_1/_2` and `_R1/_R2` read pairs.
- **sylph profiler:** `--readbased_taxotools microcosm|sylph|microcosm,sylph` chooses sourmash + YACHT (default), sylph,
  or both. New parameters `--sylph_database` (one or several `*.syldb`/`*.syl2db`), `--sylph_args`, `--enable_sylphtax`
  with `--sylph_taxonomy` (sylph-tax `taxprof`, one metadata file per database), `--sylph_datatype`
  (`taxonomic_abundance` or `sequence_abundance`). Outputs in `Readbased_Analysis/sylph/` (profiles, `.sylphmpa`,
  clade × sample table, phyloseq tables with `--readbased_postprocess phyloseq|all`). RGI-BWT also runs with sylph alone.
- **Taxonomic (genome-size-normalised) abundance for microcosm:** the processed CSV gains `f_taxonomic_at_rank` (share of
  the classified genomes: `f_weighted_at_rank` / `match_genome_bp`, renormalised per sample, as sylph's taxonomic
  abundance) and `match_genome_bp` (genome size = `unique_intersect_bp` / `f_match`, so values can be checked); all other
  columns are unchanged. New `--microcosm_datatype sequence_abundance|taxonomic_abundance` (default
  `sequence_abundance` = `n_unique_kmers` as before) chooses the value of the microcosm phyloseq `otu_table.csv`;
  `post_processing.py --datatype` (module-managed, cannot be set through `--readbased_postprocess_options`).
  `taxonomic_abundance` / `f_taxonomic_at_rank` is the share of classified genomes only. Unclassified reads have no genome size, so there is no unclassified row/value in this result (empty in the processed CSV, absent from the phyloseq `otu_table.csv`), and values sum to 100% of the classified part. Use `sequence_abundance` / `f_weighted_at_rank` to see the unclassified fraction. `f_taxonomic_at_rank` is a proportion, not a count: the `taxonomic_abundance` phyloseq table is not suitable for count-based differential abundance tools (DESeq2, ANCOM-BC2, ALDEx2); use `sequence_abundance` (k-mer pseudo-counts) for those.
- Several sourmash databases (`--sourmash_database db1.zip,db2.zip` with one taxonomy each in
  `--sourmash_taxonomy_csv`); YACHT, which takes one database, is skipped in that case.
- Per-sample YACHT in single-sketch mode; `--enable_copymergedseqs`, `--enable_copysketch`,
  `--enable_copysketch_singles` and `--enable_copyintermediate` control publishing of intermediate files.

#### Bacterial genome downstream analysis ([#86](https://github.com/tnmquann/microcosm/issues/86))
- **Standalone genomes:** `--genome_input` CSV (`sample_id,fasta`, optional `run_id,group,assembler,lineage`). A valid
  GTDB lineage is used as given; a blank lineage is classified by the pipeline. Relative FASTA paths are resolved
  against the CSV location.
- **Bins from the assembly route** go through the same layer with `--enable_bacterial_downstream`.
- Only genomes resolved as `d__Bacteria` are analysed; the others are listed in
  `Bacterial_Analysis/routing/{excluded,unresolved}_genomes.tsv`, with the classifier's reason for unresolved genomes
  (e.g. `no_resolved_lineage_from_BIN_CLASSIFICATION (gtdbtk: No bacterial or archaeal marker)`).
- **Optional GTDB-Tk classifier:** `--bin_classifier gtdbtk --gtdbtk_db <R226>` (`classify_wf`, results in
  `Taxonomy/GTDB-Tk/`; `--gtdbtk_args`, `--gtdbtk_pplacer_cpus`, `--gtdbtk_pplacer_scratch`). sourmash stays the default.
- **General typing:** MLST, VirulenceFinder, PlasmidFinder.
- **AMR:** AMRFinderPlus (`--plus`, organism chosen from the lineage), ABRicate, RGI main (contig mode), ResFinder with
  PointFinder and DisinFinder, DeepARG; every report converted with hAMRonization, summarised, and normalised with
  ARGnorm.
- **Klebsiella / Escherichia:** Kleborate v3 with the preset chosen from the lineage (`kpsc`, `kosc`, `escherichia`).
- **Salmonella:** SISTR and SeqSero2; the SISTR serovar routes `Typhi` to Mykrobe + GenoTyphi and `Paratyphi A` to
  Paratype.
- **Configurable steps:** `--skip_<tool>` for every tool, `--<tool>_args` for every tool, lineage rule tables
  (`--kleborate_preset_map`, `--amrfinderplus_organism_map`; GTDB placeholder suffixes such as `_A` are ignored when
  matching), and an optional per-lineage decision table `--bacterial_decision_table` (y/n step columns plus per-lineage
  `<tool>_args`, `amrfinderplus_organism` and `resfinder_species` columns; example in
  `assets/bacterial_decision_table_example.tsv`).
- **Databases:** every database parameter is optional; a missing database is downloaded at a fixed version (database
  revisions selectable with `--virulencefinder_db_revision`, `--resfinder_db_revision`, `--paratype_revision`) and saved
  to `${outdir}/Databases/<Tool>/` (`--save_amrfinderplus_db`, `--save_rgi_db`, `--save_resfinder_db`,
  `--save_deeparg_db`, `--save_virulencefinder_db`, `--save_paratype_db`, default `true`).
- **Outputs** in `${outdir}/Bacterial_Analysis/` (`routing/`, `amr/`, `general_typing/`, `klebsiella/`, `salmonella/`),
  one file per genome and one `summary/<prefix>_<tool>.tsv` per tool.
- Console task tags name the genome / bin being analysed (e.g. `VIRULENCEFINDER_TYPING (MEGAHIT-COMEBin-sample.0)`).

#### MultiQC report
- New microcosm-styled **MultiQC report** `${outdir}/MultiQC/<prefix>_multiqc_report.html` (`--skip_multiqc`,
  `--multiqc_config`, `--multiqc_extra_config`, `--multiqc_logo`, `--multiqc_replace_names`, `--multiqc_sample_names`).
- Sections: read QC (FastQC raw / after host removal, fastp, hostile); microcosm top taxa (tab per rank, following
  `--readbased_postprocess_options`); sylph profile and sylph-tax; RGI bwt (table + AMR gene families); QUAST and Bowtie2
  for assemblies; contigs (SeqKit + samtools coverage, Pyrodigal or Prokka, geNomad, Tiara, skani); bins (Tiara domains,
  QUAST, assembly_stats, CheckM2, CheckM, BUSCO, GUNC, Prokka / Bakta, GTDB-Tk or sourmash gather, bin taxonomy and
  summary); bacterial genomes (overview: species, MLST, SISTR serovar, AMR genes per tool; Kleborate: ST, scores, K/O
  locus, virulence loci; Salmonella: SISTR/SeqSero2 serovars, cgMLST, follow-up route, GenoTyphi/Paratype genotype; RGI
  main table + gene families); run summary (parameters that differ from the defaults) and software versions.
- Tools without a MultiQC module are summarised by `bin/py_scripts/multiqc/tool_multiqc.py`, one task per tool, so a
  skipped or failing tool never affects the other sections.
- All software versions of a run are collected in `${outdir}/pipeline_info/microcosm_software_versions.yml`.

#### Other
- Bakta and Prokka annotation options exposed as parameters (`--annotation_bakta_*`, `--annotation_prokka_*`,
  `--annotation_pyrodigal_usespecialstopcharacter`, `--prokka_bins_with_compliance`).
- `--skani_search_options`, `--exclude_unbins_from_postbinning`, `--help`, `--help_full`, `--show_hidden`.
- `test_data/`: small reusable inputs (eight RefSeq bacterial genomes with `genome_input` CSVs and decision tables, a
  skani database, a GTDB-Tk failure case, two sourmash databases, a read simulation script), documented in
  `test_data/README.md`.

### Changed

- Strict-syntax refactor of all local modules and subworkflows (nf-core-style layout, `channel.*` factories, explicit
  closure parameters, helper scripts staged as inputs, topic-based version outputs).
- nf-schema plugin 2.7.2; schema updated with all new parameters.
- Every local module has a pinned container for Docker / Singularity / Apptainer and a Conda definition; short
  `biocontainers/` image names resolve on quay.io.
- Read-based post-processing applies `--min_coverage 0.05` by default.
- `--sylph_datatype` now defaults to `sequence_abundance` (was `taxonomic_abundance`), matching the new
  `--microcosm_datatype`; both profilers report the share of reads unless `taxonomic_abundance` is asked for. To keep the
  previous sylph tables, add `--sylph_datatype taxonomic_abundance`.
- Copyright: 2026 TON NGOC MINH QUAN.

### Fixed

- Random Bakta crash `AttributeError: 'str' object has no attribute 'decode'` (upstream bakta#424).
- Reads were mapped twice per assembly (BWA-MEM2 for contig analysis, `--binprepare_mappertool` for binning) and two
  BAM sets were published. Reads are now mapped once with `--binprepare_mappertool` (`bowtie2` default, or `bwamem2`);
  contig coverage and binning share the sorted BAM, published once in `Binning/mapping/sorted_bam/`
  (`ContigsAnalysis/mapped_reads/` is gone).
- MultiQC put Prokka results of Binette bins (no `.fa` in the name) in "Prokka: contigs". Contig Prokka files are
  now named `<assembler>-<sample>.contigs.prokka.*`, and every other Prokka file is reported under "Prokka: bins".
- Clean tool versions in `microcosm_software_versions.yml`: Kleborate (no `tput` warning), `sed` in sourmash fastmultigather, `cat` in read merging.
- `ASSEMBLY_STATS` null handling; `BIN_CLASSIFICATION` version export; `DOMAIN_CLASSIFICATION` for MAGs given with
  `--postbinning_input`.
- `HOSTILE_CLEAN` outputs sometimes not recognised; `--spades_options` not applied; `SAMTOOLS_SORT` input errors.
- Duplicate input declarations in the read-based finalization module; `SEQKIT_FX2TAB` `ext.suffix` usage.

### Dependencies

| Tool | 1.0.2 | 2.0.0 |
|---|---|---|
| Nextflow | ≥ 25.04.6 | ≥ 26.04 |
| nf-schema | - | 2.7.2 |
| Bakta | 1.11.4 | 1.12.0 (db download 1.11.4) |
| CheckM | 1.2.3 | 1.2.5 |
| csvtk | 0.31.0 | 0.37.0 |
| fastp | 0.24.0 | 1.1.0 |
| geNomad | 1.11.0 | 1.12.0 |
| GTDB-Tk | 2.5.2 | 2.5.2 (pinned: 2.7.2 needs GTDB R232) |
| GUNC | 1.0.6 | 1.1.0 |
| hostile | 2.0.1 | 2.0.2 |
| MultiQC | 1.29 | 1.35 |
| Pyrodigal | 3.6.3 | 3.7.1 |
| RGI | 6.0.5 | 6.0.8 |
| skani | 0.3.0 | 0.2.2 (current nf-core `skani/search` module) |
| sylph / sylph-tax | - | 1.0.0 / 1.9.2 |
| AMRFinderPlus | - | 4.2.7 |
| ABRicate | - | 1.0.1 |
| ResFinder | - | 4.7.2 |
| DeepARG | - | 1.0.4 |
| hAMRonization | - | 1.1.9 |
| ARGnorm | - | 0.8.0 |
| MLST | - | 2.25.0 |
| VirulenceFinder | - | 3.2.1 |
| PlasmidFinder | - | 2.1.6 |
| Kleborate | - | 3.2.4 |
| SISTR | - | 1.1.1 |
| SeqSero2 | - | 1.2.1 |
| Mykrobe / GenoTyphi | - | 0.11.0 / 1.9.1 |

**Full changelog**: [1.0.2...2.0.0](https://github.com/tnmquann/microcosm/compare/1.0.2...2.0.0)
