// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process METABAT2_METABAT2 {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // microcosm patch (2.0.2): MetaBAT2 2.18 (latest release; nf-core pins 2.17)
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/metabat2:2.18--h38e344b_2'
        : 'quay.io/biocontainers/metabat2:2.18--h38e344b_2'}"

    input:
    tuple val(meta), path(fasta, stageAs: 'input_bins/'), path(depth)

    output:
    tuple val(meta), path("*.tooShort.fa.gz"), optional: true, emit: tooshort
    tuple val(meta), path("*.lowDepth.fa.gz"), optional: true, emit: lowdepth
    tuple val(meta), path("*.unbinned.fa.gz"), optional: true, emit: unbinned
    tuple val(meta), path("*.tsv.gz"), optional: true, emit: membership
    tuple val(meta), path("*[!lowDepth|tooShort|unbinned].fa.gz"), optional: true, emit: fasta
    tuple val("${task.process}"), val('metabat2'), eval('metabat2 --help 2>&1 | sed -n "2s/.*:\\([0-9]*\\.[0-9]*\\).*/\\1/p"'), emit: versions_metabat2, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def clean_depth = depth.toString() - ~/\.gz$/
    def decompress_depth = depth && depth.toString() != clean_depth ? "gzip -d -f ${depth}" : ""
    def depth_input = depth ? "-a ${clean_depth}" : ""
    // microcosm patch (2.0.2): MetaBAT2 2.18 writes the memberships to <prefix>.MemberMatrix.txt (2.17: <prefix>) and adds
    // "<TAB>total_depth=...<TAB>sample_depths=..." to bin FASTA headers; keep the contig id only, as 2.17 wrote it, because
    // DAS Tool Fasta_to_Contig2Bin.sh, Binette and Tiara read the whole header line as the contig name.
    """
    ${decompress_depth}

    metabat2 \\
        ${args} \\
        -i ${fasta} \\
        ${depth_input} \\
        -t ${task.cpus} \\
        --saveCls \\
        -o ${prefix}

    if [ -f ${prefix}.MemberMatrix.txt ]; then
        gzip -cn ${prefix}.MemberMatrix.txt > ${prefix}.tsv.gz
    else
        gzip -cn ${prefix} > ${prefix}.tsv.gz
    fi
    # header = contig id only
    find . -maxdepth 1 -name "*.fa" -type f -exec sed -i '/^>/s/[[:space:]].*//' {} +
    find . -maxdepth 1 -name "*.fa" -type f | xargs -t -n 1 bgzip -@ ${task.cpus}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def decompress_depth = depth ? "gzip -d -f ${depth}" : ""
    def depth_file = depth ? "-a ${depth.baseName}" : ""
    """
    echo "" | gzip > ${prefix}.1.fa.gz
    echo "" | gzip > ${prefix}.1.tooShort.fa.gz
    echo "" | gzip > ${prefix}.1.lowDepth.fa.gz
    echo "" | gzip > ${prefix}.1.unbinned.fa.gz
    echo "" | gzip > ${prefix}.tsv.gz
    echo "${args}"
    echo "${decompress_depth}"
    echo "${depth_file}"
    """
}
