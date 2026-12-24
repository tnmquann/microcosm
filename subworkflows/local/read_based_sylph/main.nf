#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// Authors: @tnmquann
// Maintainers: @tnmquann

/*
 * Read-based profiling with sylph (--readbased_taxotools sylph).
 * Paired or long reads go straight to sylph profile (no MERGE_PAIREDENDSEQS).
 * Samples without any genome above sylph's thresholds are left out of sylph-tax and the merged tables, with a warning.
 * --enable_sylphtax adds sylph-tax taxprof and a merged table in the
 * --sylph_datatype column; --readbased_postprocess phyloseq|all adds phyloseq tables.
 * run_rgi: RGI-BWT runs here when the microcosm (sourmash) branch is not selected.
 */

include { SYLPH_PROFILE } from '../../../modules/nf-core/sylph/profile/main'
include { SYLPHTAX_TAXPROF } from '../../../modules/nf-core/sylphtax/taxprof/main'
include { SYLPH_POSTPROCESS } from '../../../modules/local/sylph/postprocess/main'
include { RGI_BWT_READS } from '../rgi_bwt_reads/main'
include { POSTPROCESS_READBASED } from '../../../modules/local/finalize/postprocess_readbased/main'
include { pathList } from '../utils_microcosm/main'

workflow READ_BASED_SYLPH {
    take:
    cleaned_reads_ch // channel: [ val(meta), [ reads ] ]
    output_prefix    // val: run prefix (outdir basename)
    run_rgi          // val: true when RGI-BWT is not run by the microcosm branch

    main:
    def versions_ch = channel.empty()
    def ch_rgi_results = channel.empty()
    def ch_sylphtax = channel.empty()
    def ch_merged = channel.empty()
    def ch_phyloseq = channel.empty()

    if (!params.sylph_database) {
        error "Missing required parameter for sylph profiling: --sylph_database"
    }

    SYLPH_PROFILE(cleaned_reads_ch, pathList(params.sylph_database, 'sylph_database'))

    if (params.enable_sylphtax) {
        if (!params.sylph_taxonomy) {
            error "--enable_sylphtax needs --sylph_taxonomy (sylph-tax metadata file(s), e.g. gtdb_r226_metadata.tsv.gz)"
        }
        def sylph_databases = pathList(params.sylph_database, 'sylph_database')
        def sylph_taxonomies = pathList(params.sylph_taxonomy, 'sylph_taxonomy')
        // sylph-tax labels a genome only from the metadata of its database; a missing file leaves that
        // database's genomes without lineage and sylph-tax does not fail, so check the pairing up front.
        if (sylph_taxonomies.size() != sylph_databases.size()) {
            error("--sylph_taxonomy has ${sylph_taxonomies.size()} file(s) but --sylph_database has ${sylph_databases.size()}: give one sylph-tax metadata file per database, in the same order (e.g. --sylph_database gtdb-r226-c200-dbv2.syl2db,fungi-refseq-2025-10-11-c200-dbv1.syldb --sylph_taxonomy gtdb_r226_metadata.tsv.gz,fungi_refseq_2025-10-11_metadata.tsv.gz)")
        }
        // sylph-tax writes no file for a profile without genomes (e.g. a low-depth sample) and its task would fail: skip these samples
        def profiles_with_genomes = SYLPH_PROFILE.out.profile_out.filter { meta, profile ->
            def has_genomes = workflow.stubRun || profile.readLines().findAll { line -> line.trim() }.size() > 1
            if (!has_genomes) {
                log.warn("sylph found no genome above its thresholds in sample '${meta.id}': sylph-tax is skipped for it and the sample is not in the merged sylph tables.")
            }
            return has_genomes
        }
        SYLPHTAX_TAXPROF(profiles_with_genomes, sylph_taxonomies)
        ch_sylphtax = SYLPHTAX_TAXPROF.out.taxprof_output

        def make_phyloseq = params.readbased_postprocess in ['all', 'phyloseq']
        SYLPH_POSTPROCESS(
            ch_sylphtax
                .toSortedList { a, b -> a[0].id <=> b[0].id }
                .filter { records -> records }
                .map { records -> tuple(records.collect { record -> record[0].id }, records.collect { record -> record[1] }) },
            output_prefix,
            params.sylph_datatype,
            make_phyloseq,
            file("${projectDir}/bin/py_scripts/read_based/sylph_postprocess.py", checkIfExists: true)
        )
        ch_merged = SYLPH_POSTPROCESS.out.merged
        ch_phyloseq = SYLPH_POSTPROCESS.out.phyloseq
    }

    if (run_rgi && params.enable_rgi_bwt) {
        RGI_BWT_READS(cleaned_reads_ch)
        versions_ch = versions_ch.mix(RGI_BWT_READS.out.versions)
        ch_rgi_results = RGI_BWT_READS.out.outdir

        // Collecting the RGI-BWT folders of all samples needs no taxonomy table, so it also runs without sourmash + YACHT
        if (params.readbased_postprocess in ['rgi_bwt', 'all']) {
            POSTPROCESS_READBASED(
                RGI_BWT_READS.out.outdir
                    .map { _meta, rgi_dir -> rgi_dir }
                    .collect()
                    .map { rgi_dirs -> [[id: output_prefix], output_prefix, 'rgi_bwt', false, false, ' ', [], rgi_dirs] },
                params.microcosm_datatype,
                file("${projectDir}/bin/py_scripts/read_based/post_processing.py", checkIfExists: true)
            )
            versions_ch = versions_ch.mix(POSTPROCESS_READBASED.out.versions)
        }
    }

    emit:
    profile = SYLPH_PROFILE.out.profile_out
    sylphtax = ch_sylphtax
    merged = ch_merged
    phyloseq = ch_phyloseq
    rgi_results = ch_rgi_results
    versions = versions_ch
}
