#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// Authors: @tnmquann
// Maintainers: @tnmquann

/*
 * RGI bwt on cleaned reads (--enable_rgi_bwt): paired short reads or single-end long reads.
 * Without --rgi_preparecarddb_dir the CARD database is downloaded first.
 */

include { RGI_PREPARECARDDB } from '../../../modules/local/rgi/preparecarddb/main'
include { RGI_BWT_INDEX } from '../../../modules/local/rgi/bwtindex/main'
include { RGI_BWT } from '../../../modules/local/rgi/bwt/main'

workflow RGI_BWT_READS {
    take:
    cleaned_reads_ch // channel: [ val(meta), [ reads ] ]

    main:
    def versions_ch = channel.empty()
    def ch_rgi_db
    if (params.rgi_preparecarddb_dir) {
        ch_rgi_db = channel.value(file(params.rgi_preparecarddb_dir, checkIfExists: true))
    } else {
        RGI_PREPARECARDDB([])
        ch_rgi_db = RGI_PREPARECARDDB.out.db
        versions_ch = versions_ch.mix(RGI_PREPARECARDDB.out.versions)
    }

    RGI_BWT_INDEX(ch_rgi_db)
    RGI_BWT(
        cleaned_reads_ch.map { meta, reads ->
            def read_files = [reads].flatten()
            [meta, read_files[0], read_files[1] ?: []] // long reads have no read two
        },
        ch_rgi_db,
        RGI_BWT_INDEX.out.index,
        file("${projectDir}/bin/py_scripts/read_based/rgi_bwt_longread.py", checkIfExists: true)
    )
    versions_ch = versions_ch.mix(RGI_BWT.out.versions)

    emit:
    outdir = RGI_BWT.out.outdir
    versions = versions_ch
}
