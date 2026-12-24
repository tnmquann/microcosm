#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// Authors: @tnmquann
// Maintainers: @tnmquann

/*
 * Shared helpers for microcosm subworkflows.
 */

// Comma-separated path parameter -> list of checked files
// (e.g. --sourmash_database "db1.zip,db2.zip", --sylph_database "a.syldb,b.syldb").
def pathList(value, param_name) {
    def paths = (value ?: '').toString().tokenize(',').collect { path_text -> path_text.trim() }.findAll { path_text -> path_text }
    if (!paths) {
        error("--${param_name} is empty")
    }
    return paths.collect { path_text -> file(path_text, checkIfExists: true) }
}

// Files in one fixed order (name, then path). groupTuple() and collect() keep task-completion order, so tables concatenated from
// such a list would change their row order between runs.
def sortByName(files) {
    return [files].flatten().sort(false) { a, b -> a.name <=> b.name ?: a.toString() <=> b.toString() }
}

// --bin_classifier: sourmash (default) or gtdbtk; both give GTDB lineages to the bacterial routing.
def binClassifier() {
    def classifier = (params.bin_classifier ?: 'sourmash').toString().trim().toLowerCase()
    if (!(classifier in ['sourmash', 'gtdbtk'])) {
        error("Unsupported --bin_classifier '${params.bin_classifier}'. Use sourmash or gtdbtk.")
    }
    return classifier
}

// Database inputs of the chosen bin classifier are set (--genome_input rows without lineage need them).
def binClassificationAvailable() {
    return binClassifier() == 'gtdbtk'
        ? params.gtdbtk_db as boolean
        : (params.sourmash_database && params.sourmash_taxonomy_csv) as boolean
}

// YACHT takes one database, so several --sourmash_database entries imply --skip_yacht.
def yachtSkipped() {
    def database_count = (params.sourmash_database ?: '').toString().tokenize(',').findAll { path_text -> path_text.trim() }.size()
    return params.skip_yacht || database_count > 1
}

// --readbased_taxotools: 'microcosm' (sourmash + YACHT), 'sylph', or both comma-separated.
def readbasedTaxotools() {
    def tools = (params.readbased_taxotools ?: 'microcosm').toString().tokenize(',').collect { tool -> tool.trim().toLowerCase() }.findAll { tool -> tool }.unique()
    def unknown = tools.findAll { tool -> !(tool in ['microcosm', 'sylph']) }
    if (!tools || unknown) {
        error("Unsupported --readbased_taxotools '${params.readbased_taxotools}'. Use microcosm, sylph, or microcosm,sylph.")
    }
    return tools
}

// --binqc_tool: one or more of busco, checkm, checkm2, comma-separated (e.g. "checkm2,checkm").
def binqcTools() {
    def tools = (params.binqc_tool ?: '').toString().tokenize(',').collect { tool -> tool.trim().toLowerCase() }.findAll { tool -> tool }.unique()
    def unknown = tools.findAll { tool -> !(tool in ['busco', 'checkm', 'checkm2']) }
    if (!tools || unknown) {
        error("Unsupported --binqc_tool '${params.binqc_tool}'. Use busco, checkm, checkm2, or several of them comma-separated.")
    }
    return tools
}

// Long-read platforms of the CSV column long_reads_platform, with their minimap2 preset (host removal).
def longreadPresets() {
    return [ont: 'map-ont', pacbio_hifi: 'map-hifi']
}

// long_reads_platform cell -> ont (default) or pacbio_hifi.
def longreadPlatform(value, sample_id) {
    def platform = value?.toString()?.trim()?.toLowerCase() ?: 'ont'
    if (!longreadPresets().containsKey(platform)) {
        error("Sample ${sample_id}: unsupported long_reads_platform '${value}'. Use ${longreadPresets().keySet().join(' or ')}.")
    }
    return platform
}

// --longread_qc_tool: fastplong (default) or chopper (with Porechop_ABI for ONT adapters).
def longreadQcTool() {
    def tool = (params.longread_qc_tool ?: 'fastplong').toString().trim().toLowerCase()
    if (!(tool in ['fastplong', 'chopper'])) {
        error("Unsupported --longread_qc_tool '${params.longread_qc_tool}'. Use fastplong or chopper.")
    }
    return tool
}

// Name of the host index: --hostile_ref_name (file name inside --hostile_reference), else --hostile_index.
def hostileIndexName() {
    return params.hostile_ref_name ?: params.hostile_index ?: 'human-t2t-hla'
}
