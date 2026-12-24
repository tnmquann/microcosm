// Filtered copy of the RGI bwt gene tables of long-read samples, next to the original tables in Post_processing.
// Runs only when --rgi_longread_min_reads and/or --rgi_longread_min_coverage is set.
process RGI_LONGREAD_FILTER {
    tag "${output_prefix}"
    label 'process_single'

    conda "conda-forge::python=3.11"
    // Standard-library Python helper.
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.11' :
        'quay.io/biocontainers/python:3.11' }"

    input:
    tuple val(output_prefix), val(single_sample_layout), path(rgi_results, stageAs: 'rgi_inputs/*')
    path filter_script

    output:
    path "${output_prefix}_rgi_bwt_filtered", emit: filtered
    tuple val("${task.process}"), val('python'), eval("python --version 2>&1 | sed 's/Python //'"), emit: versions_python, topic: versions

    script:
    """
    python ${filter_script} rgi_inputs --outdir ${output_prefix}_rgi_bwt_filtered ${task.ext.args ?: ''}
    """

    stub:
    """
    mkdir -p ${output_prefix}_rgi_bwt_filtered
    touch ${output_prefix}_rgi_bwt_filtered/filter_summary.tsv
    """
}
