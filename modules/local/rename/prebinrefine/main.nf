process RENAME_PREBINREFINE {
    tag "${meta.assembler}-${meta.binner}-${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"

    input:
    tuple val(meta), path(bins)

    output:
    tuple val(meta), path("${meta.assembler}-${meta.binner}Refined-${meta.id}*"), emit: renamed_bins
    path "versions.yml", emit: versions

    script:
    """
    if [ -n "${bins}" ]
    then
        for bin in ${bins}; do
            # BINNING emits <assembler>-<binner>-<id>.<bin>.fa.gz (CONCOCT: <id>_<bin>); <bin> may hold a dot: single contigs
            # split from the MetaBAT2 unbinned file are named unbinned.<N>
            if [[ \${bin} =~ ^"${meta.assembler}-${meta.binner}-${meta.id}"[._]([._[:alnum:]]+)\\.fa\\.gz\$ ]]; then
                num=\${BASH_REMATCH[1]}
                mv \${bin} ${meta.assembler}-${meta.binner}Refined-${meta.id}.\${num}.fa.gz
            else
                echo "ERROR: the bin filename \${bin} does not match the expected format '${meta.assembler}-${meta.binner}-${meta.id}.<bin>.fa.gz'!"
                exit 1
            fi
        done
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coreutils: \$(echo \$(mv --version 2>&1) | sed 's/^.*(GNU coreutils) //; s/ Copyright.*\$//')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.assembler}-${meta.binner}Refined-${meta.id}.1.fa.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coreutils: 9.5
    END_VERSIONS
    """
}
