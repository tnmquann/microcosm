#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// Authors: @tnmquann
// Maintainers: @tnmquann

/*
 * Preprocessing of long reads (CSV column long_reads; platform in meta.long_reads_platform):
 *   NanoPlot -> fastplong, or Porechop_ABI (ONT only) + chopper -> hostile (minimap2) -> NanoPlot
 * Every step has its own switch: --skip_nanoplot, --skip_fastplong, --skip_porechop_abi, --skip_chopper, --skip_hostile.
 */

include { NANOPLOT as NANOPLOT_RAW          } from '../../../modules/nf-core/nanoplot/main'
include { NANOPLOT as NANOPLOT_CLEANED      } from '../../../modules/nf-core/nanoplot/main'
include { FASTPLONG                         } from '../../../modules/nf-core/fastplong/main'
include { PORECHOP_ABI                      } from '../../../modules/nf-core/porechop/abi/main'
include { CHOPPER                           } from '../../../modules/nf-core/chopper/main'
include { HOSTILE_FETCH as HOSTILE_FETCH_LONGREAD } from '../../../modules/nf-core/hostile/fetch/main'
include { HOSTILE_CLEAN as HOSTILE_CLEAN_LONGREAD } from '../../../modules/nf-core/hostile/clean/main'
include { HOSTILE_LONGREAD_INDEX            } from '../../../modules/local/hostile/longreadindex/main'
include { longreadPresets; longreadQcTool; hostileIndexName } from '../utils_microcosm/main'

// Host genome for one platform in a hostile reference folder: a ready .mmi (built with the ONT preset, as hostile does) for ONT,
// else the FASTA to index. A folder with only a .mmi serves every platform.
def hostGenome(reference_dir, name, platform) {
    def mmi = file("${reference_dir}/${name}.mmi")
    def fasta = ['fa.gz', 'fa', 'fasta.gz', 'fasta'].collect { extension -> file("${reference_dir}/${name}.${extension}") }.find { path -> path.exists() }
    if (mmi.exists() && (platform == 'ont' || !fasta)) {
        return [index: true, source: mmi]
    }
    if (!fasta) {
        error("Host removal for long reads needs ${name}.mmi or ${name}.fa[.gz] in ${reference_dir} (Bowtie2 indexes are for short reads). Add the file, set --hostile_ref_name, leave --hostile_reference out to download it, or use --skip_hostile.")
    }
    return [index: false, source: fasta]
}

// A gzipped FASTQ with at least one read (fastplong writes a 0-byte file when it keeps none).
def hasReads(fastq) {
    return fastq.size() > 0 && fastq.withInputStream { stream -> new java.util.zip.GZIPInputStream(stream).read() } != -1
}

workflow PREPROCESS_LONGREAD {
    take:
    reads_ch // channel: [ val(meta), [ fastq.gz ] ]

    main:
    def ch_nanoplot_raw = channel.empty()
    def ch_nanoplot_cleaned = channel.empty()
    def ch_fastplong_json = channel.empty()
    def ch_porechop_log = channel.empty()
    def ch_hostile_json = channel.empty()
    def ch_reads = reads_ch
    def changed = false // any step that alters the reads: without one, the second NanoPlot would repeat the first

    // 1. Raw QC
    if (!params.skip_nanoplot) {
        NANOPLOT_RAW(reads_ch)
        ch_nanoplot_raw = NANOPLOT_RAW.out.txt
    }

    // 2. Adapters, read quality and length
    if (longreadQcTool() == 'fastplong') {
        if (!params.skip_fastplong) {
            FASTPLONG(ch_reads, [], false, false)
            ch_reads = FASTPLONG.out.reads
            ch_fastplong_json = FASTPLONG.out.json
            changed = true
        }
    } else {
        if (!params.skip_porechop_abi) {
            def by_platform = ch_reads.branch { meta, _reads ->
                ont: meta.long_reads_platform == 'ont'
                other: true // Porechop_ABI only knows ONT adapters
            }
            PORECHOP_ABI(by_platform.ont, [])
            ch_reads = PORECHOP_ABI.out.reads.mix(by_platform.other)
            ch_porechop_log = PORECHOP_ABI.out.log
            changed = true
        }
        if (!params.skip_chopper) {
            CHOPPER(ch_reads, [])
            ch_reads = CHOPPER.out.fastq
            changed = true
        }
    }
    ch_reads = ch_reads.filter { meta, fastq -> keepSample(meta, fastq, 'read filtering') }

    // 3. Host removal: minimap2 index per platform, then hostile
    if (!params.skip_hostile) {
        def ch_platforms = ch_reads.map { meta, _reads -> meta.long_reads_platform }.unique()
        def ch_reference
        if (params.hostile_reference) {
            ch_reference = ch_platforms.map { platform -> [platform, hostileIndexName(), file(params.hostile_reference, checkIfExists: true)] }
        } else {
            HOSTILE_FETCH_LONGREAD(ch_platforms.first().map { _platform -> params.hostile_index ?: 'human-t2t-hla' })
            ch_reference = ch_platforms.combine(HOSTILE_FETCH_LONGREAD.out.reference)
        }
        def ch_host = ch_reference
            .map { platform, name, reference_dir -> [platform, name, reference_dir, hostGenome(reference_dir, name, platform)] }
            .branch { _platform, _name, _reference_dir, genome ->
                ready: genome.index
                fasta: true
            }
        HOSTILE_LONGREAD_INDEX(ch_host.fasta.map { platform, name, _reference_dir, genome -> [platform, longreadPresets()[platform], name, genome.source] })
        def ch_host_index = ch_host.ready
            .map { platform, name, reference_dir, _genome -> [platform, "${reference_dir.name}/${name}.mmi", reference_dir] }
            .mix(HOSTILE_LONGREAD_INDEX.out.index)

        def ch_hostile_input = ch_reads
            .map { meta, fastq -> [meta.long_reads_platform, meta, fastq] }
            .combine(ch_host_index, by: 0)
            .multiMap { _platform, meta, fastq, index_path, index_dir ->
                reads: [meta, fastq]
                index: [index_path, index_dir]
            }
        HOSTILE_CLEAN_LONGREAD(ch_hostile_input.reads, ch_hostile_input.index)
        ch_reads = HOSTILE_CLEAN_LONGREAD.out.fastq.filter { meta, fastq -> keepSample(meta, fastq, 'host removal') }
        ch_hostile_json = HOSTILE_CLEAN_LONGREAD.out.json
        changed = true
    }

    // 4. QC of the reads used by the analysis
    if (!params.skip_nanoplot && changed) {
        NANOPLOT_CLEANED(ch_reads)
        ch_nanoplot_cleaned = NANOPLOT_CLEANED.out.txt
    }

    emit:
    cleaned_reads = ch_reads.map { meta, fastq -> [meta, [fastq].flatten()] }
    multiqc_files = ch_nanoplot_raw.mix(ch_nanoplot_cleaned, ch_fastplong_json, ch_porechop_log, ch_hostile_json).map { _meta, report -> report }
}

// Samples without any read left would stop sketching for the whole batch: leave them out with a warning.
def keepSample(meta, fastq, step) {
    def keep = [fastq].flatten().any { read_file -> hasReads(read_file) }
    if (!keep) {
        log.warn("Sample '${meta.id}' has no long reads left after ${step}: it is left out of the analysis.")
    }
    return keep
}
