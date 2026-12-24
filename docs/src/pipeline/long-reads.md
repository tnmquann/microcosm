# Long reads (beta)

:::{warning}
Long reads are new in the pre-release **2.1.0-beta.1**. Run it with `-r 2.1.0-beta.1`. The stable release 2.0.2 does not read them.
:::

microcosm profiles Oxford Nanopore and PacBio HiFi reads with the read-based route (`--enable_readbase`): which organisms are in the sample,
and which AMR genes are in the reads. Not supported yet: assembly and binning of long reads, and samples with both short and long reads.

```bash
nextflow run tnmquann/microcosm -r 2.1.0-beta.1 -profile singularity \
    --input samples.csv --outdir results --enable_readbase \
    --sourmash_database /db/gtdb-rs226-reps.k31.rocksdb --sourmash_taxonomy_csv /db/gtdb-rs226.lineages.csv \
    --yacht_database /db/yacht_k31.json
```

The samplesheet needs the column `long_reads` and, for HiFi, `long_reads_platform` ([Inputs](../usage/inputs.md#long-reads-beta)). The
[command builder](../usage/builder.md) writes the command and a samplesheet template for you.

## Preprocessing

| Step | Tool | Turn off |
| :--- | :--- | :--- |
| 1. Quality of the raw reads | [NanoPlot](https://github.com/wdecoster/NanoPlot) (instead of FastQC) | `--skip_nanoplot` |
| 2. Adapters, quality and length | [fastplong](https://github.com/OpenGene/fastplong) | `--skip_fastplong` |
| 2. with `--longread_qc_tool chopper` | [Porechop_ABI](https://github.com/bonsai-team/Porechop_ABI) (Nanopore only), then [chopper](https://github.com/wdecoster/chopper) | `--skip_porechop_abi`, `--skip_chopper` |
| 3. Host reads | [hostile](https://github.com/bede/hostile) with minimap2 | `--skip_hostile` |
| 4. Quality of the cleaned reads | NanoPlot | `--skip_nanoplot` |

`--skip_preprocess` turns all of it off. fastplong cuts a read in two when it finds an adapter in the middle, so a sample can have slightly more reads after this step. A sample without any read left is left out of the analysis, with a warning.

**Which reads are kept.** Reads need a mean quality of 7 (`--longread_min_quality`) and 200 bp (`--longread_min_length`), with either tool.
These limits are loose on purpose. Clinical samples can hold many short reads: in one public sputum sample, 63% of the first 10,000 reads were below
500 bp, and limits of Q10 and 1000 bp would have kept only 10% of its reads. For recent basecalling, `--longread_min_quality 10` is a good start.

**Host removal** needs about 13 GB of memory for the human genome. Without `--hostile_reference` the index is downloaded and kept in
`Databases/hostile_longread/reference/`; pass that folder next time. With `--hostile_reference`, the folder must hold `<name>.fa`, `<name>.fa.gz` or `<name>.mmi`, where `<name>` is `--hostile_index`; the Bowtie2 files (`.bt2`) are for short reads only.
The minimap2 index is built once per run and platform, with the preset `map-ont` or `map-hifi`.

## Taxonomic profiles

sourmash + YACHT and sylph work as for short reads; see [Read-based analysis](read-based.md). A sample in which sylph or YACHT finds no genome of the
database (for example a very small sample) is skipped in that step. The log names it, and it is missing from the merged tables of that tool.

## AMR genes (experimental)

`--enable_rgi_bwt` maps long reads to CARD with KMA, one read at a time instead of in pairs. Nanopore samples use KMA's Nanopore base calling
(`--rgi_kma_longread_args`, default `-bcNano`); HiFi samples use plain KMA (`--rgi_kma_hifi_args`). `--rgi_aligner` must stay `kma`.

:::{caution}
**EXPERIMENTAL.** Confirm genes of interest before you use them. Close homologues, such as *van* and *qac* genes, can still be false positives.
:::

:::{caution}
`--rgi_include_other_models` adds mutation and rRNA models. RGI bwt reports these genes when reads map to them; it does not check that the resistance mutation is
there. A susceptible isolate can therefore show entries such as "23S rRNA with mutation conferring resistance to ...", also from related species. This holds for
short and long reads.
:::

The MultiQC report has its own section for long reads, with a red box, and shows only genes with **at least 10 mapped reads and 60% average coverage**.
This filter does not touch the result files.

| You set | MultiQC report | `--readbased_postprocess all` or `rgi_bwt` |
| :--- | :--- | :--- |
| nothing | ≥ 10 reads and ≥ 60% coverage | original tables only |
| `--rgi_longread_min_reads 20` | ≥ 20 reads and ≥ 60% coverage | original tables, and a copy with ≥ 20 reads |
| both limits | your two limits | original tables, and a copy with both limits |

## Output files

:::{dropdown} Output files
- `Preprocess/QC/Raw_reads/[sample_id]/[sample_id]_raw.*`: NanoPlot report and `NanoStats.txt` of the raw reads
- `Preprocess/QC/Remove_HostGenome/[sample_id]/[sample_id]_cleaned.*`: the same for the cleaned reads (`Preprocess/QC/Trimming/` with `--skip_hostile`)
- `Preprocess/Trimming/[sample_id]/[sample_id].fastplong.fastq.gz` or `.chopper.fastq.gz`: trimmed and filtered reads; `report/`: fastplong report or Porechop_ABI log
- `Preprocess/Remove_HostGenome/[sample_id]/cleaned_reads/`: reads without host reads; `report/[sample_id].json`: number of removed reads
- `Readbased_Analysis/rgi_bwt/[sample_id]/`: all RGI bwt tables, not filtered
- `Readbased_Analysis/Post_processing/[prefix]_rgi_bwt_filtered/`: `[sample_id].gene_mapping_data.filtered.txt` and `filter_summary.tsv` (genes before and after)
:::
