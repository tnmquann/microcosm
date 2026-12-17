#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { MEGAHIT } from '../../../modules/nf-core/megahit/main'
include { SPADES as METASPADES } from '../../../modules/nf-core/spades/main'
include { PIGZ_COMPRESS as PIGZ_SPADES_GRAPH } from '../../../modules/nf-core/pigz/compress/main'
include { QUAST_METAQUAST as METAQUAST } from '../../../modules/local/quast/metaquast/main'
include { CONTIG_ANALYSIS } from '../contig_analysis/main'
include { BINNING_BAMABUND } from '../binning_bamabund/main'

workflow ASSEMBLY_BASED {
    take:
    cleaned_reads_ch // Channel: [ val(meta), [ reads ] ]

    main:
    versions_ch = channel.empty()
    ch_megahit_outputs = channel.empty()
    ch_metaspades_outputs = channel.empty()
    ch_assemblies_for_quast = channel.empty()
    def ch_multiqc_files = channel.empty()

    // MEGAHIT Assembly
    if (!params.skip_megahit) {
        ch_megahit_input = cleaned_reads_ch.map { meta, reads -> 
            def reads_list = reads.collect()
            def sorted_reads = reads_list.sort()
            def read1 = sorted_reads[0]
            def read2 = sorted_reads.size() > 1 ? sorted_reads[1] : null
            [meta, read1 ? [read1] : [], read2 ? [read2] : []]
        }

        MEGAHIT(ch_megahit_input)
        versions_ch = versions_ch.mix(MEGAHIT.out.versions_megahit)
        ch_megahit_outputs = MEGAHIT.out.contigs.map { meta, assembly ->
            def meta_new = meta + [assembler: 'MEGAHIT']
            [meta_new, assembly]
        }
        ch_assemblies_for_quast = ch_assemblies_for_quast.mix(ch_megahit_outputs)
    }

    // METASPADES Assembly
    if (!params.skip_spades) {
        ch_spades_input = cleaned_reads_ch.map { meta, reads -> 
            def reads_list = reads.collect()
            def sorted_reads = reads_list.sort()
            def illumina = sorted_reads.size() > 1 ? sorted_reads : [sorted_reads[0]]
            meta.single_end = sorted_reads.size() <= 1
            [meta, illumina, [], []]
        }

        METASPADES(ch_spades_input, [], [])
        versions_ch = versions_ch.mix(METASPADES.out.versions_spades)
        // Simplified assembly graph and contig/scaffold paths: gzipped in a separate task so SPAdes itself stays cached
        if (params.save_spades_graph) {
            ch_spades_graph = METASPADES.out.gfa_simplified
                .mix(METASPADES.out.paths.transpose())
            PIGZ_SPADES_GRAPH(ch_spades_graph)
        }

        ch_metaspades_outputs = METASPADES.out.contigs.map { meta, assembly ->
            def meta_new = meta + [assembler: 'SPAdes']
            [meta_new, assembly]
        }
        ch_assemblies_for_quast = ch_assemblies_for_quast.mix(ch_metaspades_outputs)
    }

    // Combine all assemblies for downstream analysis
    ch_all_assemblies = ch_megahit_outputs.mix(ch_metaspades_outputs)

    // QUAST Analysis (can run in parallel with CONTIG_ANALYSIS)
    if (!params.skip_quast) {
        METAQUAST(ch_assemblies_for_quast)
        versions_ch = versions_ch.mix(METAQUAST.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(METAQUAST.out.report) // MultiQC "QUAST: assembly"
    }

    // Read mapping, done once with --binprepare_mappertool (bowtie2 default, or bwamem2):
    // contig coverage and binning depths share the same sorted BAM.
    def ch_bam_bai = channel.empty()
    def ch_sorted_bam = channel.empty()
    if (!params.skip_binning_bamabund || !params.skip_contig_analysis) {
        BINNING_BAMABUND(ch_all_assemblies, cleaned_reads_ch)
        versions_ch = versions_ch.mix(BINNING_BAMABUND.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(BINNING_BAMABUND.out.multiqc_files) // MultiQC "Bowtie2: reads mapped to assemblies"
        ch_bam_bai = BINNING_BAMABUND.out.bam_bai
        // drop reads_id so the BAM meta matches the assembly meta used by the other contig steps
        ch_sorted_bam = BINNING_BAMABUND.out.bam.map { meta, bam -> [meta.findAll { key, _value -> key != 'reads_id' }, bam] }
    }

    // CONTIG_ANALYSIS (runs in parallel with QUAST)
    def contig_analysis_coverage = channel.empty()
    def contig_analysis_versions = channel.empty()
    def contig_analysis_bundle = channel.empty()
    
    if (!params.skip_contig_analysis) {
        CONTIG_ANALYSIS(ch_all_assemblies, ch_sorted_bam)
        contig_analysis_coverage = CONTIG_ANALYSIS.out.coverage
        contig_analysis_versions = CONTIG_ANALYSIS.out.versions
        contig_analysis_bundle = CONTIG_ANALYSIS.out.contig_qc_bundle
        ch_multiqc_files = ch_multiqc_files.mix(CONTIG_ANALYSIS.out.multiqc_files) // MultiQC "Contig analysis", "Contig domains (Tiara)", "Contig ANI search (skani)"
        versions_ch = versions_ch.mix(contig_analysis_versions)
    }

    emit:
    megahit_contigs = ch_megahit_outputs
    metaspades_contigs = ch_metaspades_outputs
    versions = versions_ch.ifEmpty(null)
    quast_qc = params.skip_quast ? null : METAQUAST.out.qc
    contig_qc_coverage = contig_analysis_coverage.ifEmpty(null)
    contig_qc_bundle = contig_analysis_bundle.ifEmpty(null)
    bam_bai = ch_bam_bai // [meta, [bam], [bai]] per assembly, for binning
    multiqc_files = ch_multiqc_files
}
