#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Domain of each bin from the Tiara classification of its contigs (--bin_domain_classification)
 */

// Include nf-core modules
include { TIARA_TIARA                                                  } from '../../../modules/nf-core/tiara/tiara/main'
include { DASTOOL_FASTATOCONTIG2BIN as DASTOOL_FASTATOCONTIG2BIN_TIARA } from '../../../modules/nf-core/dastool/fastatocontig2bin/main'

// Include local modules
include { TIARA_CLASSIFY                                               } from '../../../modules/local/tiara_classify/main'
include { sortByName                                                   } from '../utils_microcosm/main'

workflow DOMAIN_CLASSIFICATION {
    take:
    ch_assemblies // channel: [ val(meta), path(assembly) ]
    ch_bins       // channel: [ val(meta), path(bin) ] - one bin per item, <name>.fa or <name>.fa.gz

    main:
    ch_versions = channel.empty()

    // Run Tiara on assemblies for domain classification
    TIARA_TIARA(ch_assemblies)
    ch_versions = ch_versions.mix(TIARA_TIARA.out.versions_tiara)

    // One group per assembly: raw bins of all binners together, or the refined bins.
    // The group meta must not name a binner: it would be the one that finished first, and a new task hash on every -resume.
    ch_bins_grouped = ch_bins
        .map { meta, bin ->
            def meta_group = meta.findAll { key, _value -> !(key in ['bin_id', 'domain', 'binner']) }
            if (meta.refinement != 'refined') {
                meta_group.binner = 'allbinners'
            }
            ["${meta.id}_${meta.assembler}".toString(), meta_group, bin]
        }
        .groupTuple(by: 0)
        .map { _key, metas, bins -> [metas[0], sortByName(bins)] }

    // Generate contig2bin files for each bin group
    DASTOOL_FASTATOCONTIG2BIN_TIARA(ch_bins_grouped, 'fa')
    ch_versions = ch_versions.mix(DASTOOL_FASTATOCONTIG2BIN_TIARA.out.versions_dastool)

    // [meta, Tiara contig table, contig2bin, bins]
    ch_tiara_classify_input = DASTOOL_FASTATOCONTIG2BIN_TIARA.out.fastatocontig2bin
        .join(ch_bins_grouped)
        .map { meta, contig2bin, bins -> ["${meta.id}_${meta.assembler}".toString(), meta, contig2bin, bins] }
        .join(TIARA_TIARA.out.classifications.map { meta, tiara_table -> ["${meta.id}_${meta.assembler}".toString(), tiara_table] })
        .map { _key, meta, contig2bin, bins, tiara_table -> [meta, tiara_table, contig2bin, bins] }

    // Classify bins using Tiara results
    TIARA_CLASSIFY(ch_tiara_classify_input)
    ch_versions = ch_versions.mix(TIARA_CLASSIFY.out.versions)

    // [bin file name, domain]
    ch_bin_domains = TIARA_CLASSIFY.out.eukarya_bins.map { _meta, bins -> ['eukarya', bins] }
        .mix(TIARA_CLASSIFY.out.prokarya_bins.map { _meta, bins -> ['prokarya', bins] })
        .mix(TIARA_CLASSIFY.out.bacteria_bins.map { _meta, bins -> ['bacteria', bins] })
        .mix(TIARA_CLASSIFY.out.archaea_bins.map { _meta, bins -> ['archaea', bins] })
        .mix(TIARA_CLASSIFY.out.organelle_bins.map { _meta, bins -> ['organelle', bins] })
        .mix(TIARA_CLASSIFY.out.unknown_bins.map { _meta, bins -> ['unknown', bins] })
        .transpose()
        .map { domain, bin -> [bin.name, domain] }

    // Every input bin comes out once, with its own file: bins without a Tiara row are 'unclassified', and rows without a bin
    // (null record from the remainder join) are skipped.
    ch_classified_bins = ch_bins
        .map { meta, bin -> [bin.name, [meta, bin]] }
        .join(ch_bin_domains, remainder: true)
        .filter { row -> row[1] != null }
        .map { row ->
            def record = row[1]
            [record[0] + [domain: row[2] ?: 'unclassified'], record[1]]
        }

    emit:
    classified_bins     = ch_classified_bins                      // [meta + domain, bin]
    bin_classifications = TIARA_CLASSIFY.out.bin_classifications  // [meta, <prefix>.binclassification.tsv] (summary table, MultiQC)
    versions            = ch_versions
}
