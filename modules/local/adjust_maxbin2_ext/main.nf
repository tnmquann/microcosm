process ADJUST_MAXBIN2_EXT {
    tag "${meta.assembler}-${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"

    input:
    tuple val(meta), path(bins)

    output:
    tuple val(meta), path("*.fa.gz"), emit: renamed_bins
    tuple val("${task.process}"), val('coreutils'), eval("mv --version | sed -n '1s/.* //p'"), emit: versions_coreutils, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # every bin leaves BINNING as .fa.gz: MaxBin2 writes <prefix>.NNN.fasta.gz, VAMB <prefix>.N.fna.gz
    for file in *.fasta.gz *.fna.gz; do
        [ -e "\$file" ] || continue
        stem="\${file%.fasta.gz}"
        mv "\$file" "\${stem%.fna.gz}.fa.gz"
    done
    """

    stub:
    """
    for file in *.fasta.gz *.fna.gz; do
        [ -e "\$file" ] || continue
        stem="\${file%.fasta.gz}"
        mv "\$file" "\${stem%.fna.gz}.fa.gz"
    done
    """
}
