process MERGE_PAIREDENDSEQS {
    tag { meta.id }
    label 'process_low'

    conda "conda-forge::pigz=2.3.4"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"

    input:
    tuple val(meta), path(reads)  // two files (paired short reads) or one file (long reads)

    output:
    tuple val(meta), path("${meta.id}/${meta.id}.fastq.gz"), emit: merged_seqs
    path "versions.yml", emit: versions

    script:
    def prefix = meta.id
    def read_files = [reads].flatten()
    // One file (long reads): only the sample name is needed, because the sketch is named after this file. A hard link takes no
    // space and, unlike a symlink, stays readable in containers that do not mount the folder of the original file; copy when
    // the original is on another file system.
    def merge_cmd = read_files.size() == 1
        ? "ln \"\$(readlink -f ${read_files[0]})\" ${meta.id}/${prefix}.fastq.gz 2>/dev/null || cp -L ${read_files[0]} ${meta.id}/${prefix}.fastq.gz"
        : "cat ${read_files.join(' ')} > ${meta.id}/${prefix}.fastq.gz"
    """
    mkdir -p ${meta.id}
    ${merge_cmd}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cat: \$(cat --version 2>&1 | head -n 1 | sed 's/^.* //')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    mkdir -p ${meta.id}
    touch ${meta.id}/${prefix}.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cat: "stub_version"
    END_VERSIONS
    """
}
