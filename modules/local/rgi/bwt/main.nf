process RGI_BWT {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container 'community.wave.seqera.io/library/rgi_aria2:a94e11e18f7348f4'

    input:
    tuple val(meta), path(reads1), path(reads2)  // meta, forward_reads, reverse_reads ([] for long reads)
    path db                                       // RGI database directory (read only)
    path bwt_index, stageAs: 'bwt_index'          // RGI_BWT_INDEX: aligner index, empty when the database has it
    path longread_script                          // rgi_bwt_longread.py: KMA single-end for meta.long_reads

    output:
    tuple val(meta), path("${meta.id}"), emit: outdir        // Changed from ${prefix}/ to ${meta.id}
    tuple val(meta), path("${meta.id}/*.json"), emit: json, optional: true
    tuple val(meta), path("${meta.id}/*.txt"), emit: tsv, optional: true
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def read_two = reads2 ? "-2 ${reads2}" : ''
    // RGI 6.0.5 runs single-end KMA input as interleaved pairs and has no long-read mode: long reads go through the wrapper
    def rgi_bwt = meta.long_reads ? "RGI_KMA_LONGREAD_ARGS='${task.ext.kma_longread_args ?: ''}' python3 ${longread_script}" : 'rgi'

    """
    # Determine DB version from prepared DB folder (look for _all.fasta files)
    DB_VERSION=\$(find ${db}/ -name "card_database_*_all.fasta" -exec basename {} \\; | \\
                  sed 's/card_database_v\\([0-9.]*\\)_all.*/\\1/' | head -1)
    if [ -z "\$DB_VERSION" ]; then
        echo "WARNING: Could not determine database version from _all.fasta files, trying regular fasta files"
        DB_VERSION=\$(find ${db}/ -name "card_database_*.fasta" -exec basename {} \\; | \\
                      sed 's/card_database_v\\([0-9.]*\\).*/\\1/' | head -1 || echo "unknown")
    fi

    # Private localDB: links to the database files, so RGI never writes to (or deletes from) a shared database
    if [ ! -d "${db}/localDB" ]; then
        echo "ERROR: localDB not found in ${db}" >&2
        exit 1
    fi
    mkdir -p localDB/bwt
    find "\$(realpath ${db}/localDB)" -mindepth 1 -maxdepth 1 ! -name bwt -exec ln -s {} localDB/ \\;
    for index_dir in "\$(realpath ${db}/localDB)"/bwt/*/ "\$(realpath ${bwt_index})"/*/; do
        if [ -d "\${index_dir}" ]; then
            ln -sfn "\${index_dir%/}" "localDB/bwt/\$(basename "\${index_dir}")"
        fi
    done

    # Create output directory
    mkdir -p ${prefix}
    
    # Run RGI BWT
    ${rgi_bwt} bwt \\
        -1 ${reads1} ${read_two} \\
        -n ${task.cpus} \\
        -o ./${prefix}/${prefix} \\
        ${args} || {
        echo "ERROR: RGI bwt failed" >&2
        exit 1
    }

    # Remove intermediate files if they exist
    find "./${prefix}" -type f \\( -name "*.bam" -o -name "*.bam.bai" \\) -delete

    # Verify output files were created
    if [ ! -d "${prefix}" ] || [ -z "\$(ls -A ${prefix} 2>/dev/null)" ]; then
        echo "ERROR: RGI bwt did not produce expected output files" >&2
        exit 1
    fi

    rm -rf ./localDB

    # Get tool version with error handling
    RGI_VERSION=\$(rgi main --version 2>/dev/null || echo "unknown")

    # Create versions.yml
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        rgi: \$(echo \$RGI_VERSION)
        rgi-database: \$(echo \$DB_VERSION)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.json
    touch ${prefix}/${prefix}.txt
    touch ${prefix}/${prefix}.allele_mapping_data.txt
    touch ${prefix}/${prefix}.gene_mapping_data.txt
    touch ${prefix}/${prefix}.artifacts_mapping_stats.txt
    touch ${prefix}/${prefix}.overall_mapping_stats.txt
    touch ${prefix}/${prefix}.reference_mapping_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        rgi: "rgi-stub"
        rgi-database: "4.0.1"
    END_VERSIONS
    """
}