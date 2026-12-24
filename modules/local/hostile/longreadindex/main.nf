// minimap2 index of the host genome for hostile, built once per run and platform. Without it, every hostile task would index
// the genome again and write the .mmi next to the FASTA of the (shared) reference folder.
process HOSTILE_LONGREAD_INDEX {
    tag "${name}: ${platform}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7c/7caca3a47606de8e3460b35823193a471272aa6ab7cfafbf9aabf4615c9fa181/data'
        : 'community.wave.seqera.io/library/hostile:2.0.2--a7f5e5d341b6b94b'}"

    input:
    tuple val(platform), val(preset), val(name), path(fasta)

    output:
    // index path for hostile --index, and the folder that holds it
    tuple val(platform), val("hostile_${platform}/${name}.mmi"), path("hostile_${platform}"), emit: index
    tuple val("${task.process}"), val('minimap2'), eval("minimap2 --version"), emit: versions_minimap2, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir -p hostile_${platform}
    minimap2 -t ${task.cpus} -x ${preset} -d hostile_${platform}/${name}.mmi ${fasta}
    """

    stub:
    """
    mkdir -p hostile_${platform}
    touch hostile_${platform}/${name}.mmi
    """
}
