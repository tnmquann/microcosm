// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEMIBIN_SINGLEEASYBIN {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_gpu'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? (task.accelerator
            ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ca/cae0df6cd6506ececebd1314c3a66e67d0b35fe41616781e030549bcd3e5cabe/data'
            : 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/287fef4f4a283b14f841aef4f3a7ae140df691608ad788a401bd86e8596f81ee/data')
        : (task.accelerator
            ? 'community.wave.seqera.io/library/semibin_gzip_pytorch-gpu_cuda-version:6bab522441f6b9ba'
            : 'community.wave.seqera.io/library/semibin_gzip:4db2be90c807c8bf')}"

    input:
    tuple val(meta), path(fasta), path(bam)

    output:
    tuple val(meta), path("${prefix}/*.csv"), emit: csv
    tuple val(meta), path("${prefix}/*.h5"), emit: model, optional: true
    tuple val(meta), path("${prefix}/*.tsv"), emit: tsv
    tuple val(meta), path("${prefix}/output_bins/*.fa.gz"), emit: output_fasta, optional: true
    tuple val(meta), path("${prefix}/SemiBinRun.log"), emit: log
    tuple val("${task.process}"), val('SemiBin'), eval("SemiBin2 --version"), emit: versions_semibin, topic: versions
    tuple val("${task.process}"), val('cuda'), eval('python -c "import torch; print(torch.version.cuda or \'no CUDA available\')"'), emit: versions_cuda, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ""
    prefix = task.ext.prefix ?: "${meta.id}"
    def engine = task.accelerator ? 'gpu' : 'cpu'
    // microcosm patch (2.0.2): SemiBin2 2.6.2 images; rename bins to <prefix>.<bin>.fa.gz after the run (removed upstream)
    """

    SemiBin2 \\
        ${args} \\
        single_easy_bin \\
        --input-fasta ${fasta} \\
        --input-bam ${bam} \\
        --output ${prefix} \\
        -t ${task.cpus} \\
        --engine ${engine} \\
        ${args2}

    # keep the sample prefix on bin names so bins from different samples never clash
    shopt -s nullglob
    for filename in ${prefix}/output_bins/*.fa.gz; do
        mv "\${filename}" "${prefix}/output_bins/${prefix}.\$(basename "\${filename}")"
    done
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}
    touch ${prefix}/{contig_bins,recluster_bins_info}.tsv
    touch ${prefix}/{data,data_split}.csv
    touch ${prefix}/SemiBinRun.log
    mkdir ${prefix}/output_bins
    touch ${prefix}/output_bins/${prefix}.SemiBin_{0,1,2,3}.fa
    gzip  ${prefix}/output_bins/${prefix}.SemiBin*
    """
}
