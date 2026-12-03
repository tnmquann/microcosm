process PROCESS_READBASED_RESULTS_SINGLESKETCH {
    tag "Processing results for ${meta.id}"
    label 'process_medium'

    conda "conda-forge::pandas=2.2.3 openpyxl=3.1.5"
    // python + pandas/openpyxl/biopython + gzip/zip/unzip for container profiles (Seqera Wave, frozen)
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_openpyxl_biopython_pruned:f9da7bb46b36d191' :
        'community.wave.seqera.io/library/python_pandas_openpyxl_biopython_pruned:e8608291079924c4' }"

    input:
    tuple val(meta), path(gather_csv)
    tuple val(meta2), path(yacht_xlsx)
    path process_singlesketch_script
    path yacht_representative_script, stageAs: 'yacht_representative.py' // imported by process_singlesketch_results.py
    path yacht_config // YACHT *_config.json (--yacht_database): maps gather genomes YACHT dereplicated away

    output:
    tuple val(meta), path("*_processedresult"), emit: final_results
    path "versions.yml", emit: versions
    path "yacht_processed", optional: true

    script:
    def prefix = task.ext.prefix ?: meta.id ?: 'sample'
    def min_coverage = task.ext.min_coverage ?: 0.05
    def py_args = task.ext.py_args ?: ''
    // module-managed arguments of process_singlesketch_results.py
    def reserved = ['--yacht_config']
    def overridden = py_args.tokenize().findAll { arg -> reserved.any { flag -> arg == flag || arg.startsWith("${flag}=") } }
    if (overridden) {
        error("PROCESS_READBASED_RESULTS_SINGLESKETCH: ext.py_args cannot set the module-managed argument(s) ${overridden.join(', ')}; use --yacht_database")
    }
    """
    mkdir -p ${prefix}
    mkdir -p yacht_processed

    # Decompress the gather CSV file if needed
    if [[ ${gather_csv} == *.gz ]]; then
        gunzip -c ${gather_csv} > gather_input.csv
        GATHER_INPUT="gather_input.csv"
    else
        GATHER_INPUT="${gather_csv}"
    fi

    # Run the single-sample processing script
    python ${process_singlesketch_script} \\
        -s ${prefix} \\
        -g \$GATHER_INPUT \\
        -y ${yacht_xlsx} \\
        -o ${prefix}_processedresult \\
        --remove_unclassified \\
        --min_coverage ${min_coverage} \\
        --yacht_config ${yacht_config} \\
        $py_args

    # Copy YACHT xlsx to yacht_processed for publishing
    cp ${yacht_xlsx} yacht_processed/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        openpyxl: \$(python -c "import openpyxl; print(openpyxl.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id ?: 'sample'
    """
    mkdir -p ${prefix}_processedresult
    mkdir -p yacht_processed
    touch ${prefix}_processedresult/${prefix}_merged_sourmash_yacht.csv
    touch yacht_processed/${prefix}_yacht.xlsx
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: "stub_version"
    END_VERSIONS
    """
}
