process SPLIT_FASTA {
    tag "${meta.assembler}-${meta.binner}-${meta.id}"
    label 'process_low'

    // split_fasta.py needs only the Python standard library (2.0.2: no Biopython/pandas)
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/59/5951bec96f3d9f1ed6479d57ec97ddd2204e9dbfc08cf2383effc7f68e250669/data'
        : 'community.wave.seqera.io/library/python_gzip:6b4044626dc0e824'}"

    input:
    tuple val(meta), path(unbinned)
    path split_fasta_script

    output:
    tuple val(meta), path("${meta.assembler}-${meta.binner}-${meta.id}.*.[1-9]*.fa.gz")   , optional:true, emit: unbinned
    tuple val(meta), path("${meta.assembler}-${meta.binner}-${meta.id}.*.pooled.fa.gz")   , optional:true, emit: pooled
    tuple val(meta), path("${meta.assembler}-${meta.binner}-${meta.id}.*.remaining.fa.gz"), optional:true, emit: remaining
    path "versions.yml"                                                                   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # save unbinned contigs above thresholds into individual files, dump others in one file
    python3 ${split_fasta_script} ${unbinned} ${params.min_length_unbinned_contigs} ${params.max_unbinned_contigs} ${params.min_contig_size}

    gzip *.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    def base = "${meta.assembler}-${meta.binner}-${meta.id}.unbinned"
    """
    echo "" | gzip > ${base}.1.fa.gz
    echo "" | gzip > ${base}.pooled.fa.gz
    echo "" | gzip > ${base}.remaining.fa.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """
}
