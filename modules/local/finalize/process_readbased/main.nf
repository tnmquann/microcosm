process PROCESS_READBASED_RESULTS {
    tag "Processing results for ${meta.id}"
    label 'process_medium'

    conda "conda-forge::pandas=2.2.3 openpyxl=3.1.5"
    // python + pandas/openpyxl/biopython + gzip/zip/unzip for container profiles (Seqera Wave, frozen)
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_openpyxl_biopython_pruned:f9da7bb46b36d191' :
        'community.wave.seqera.io/library/python_pandas_openpyxl_biopython_pruned:e8608291079924c4' }"

    input:
    tuple val(meta), path(gather_csv)
    tuple val(_meta_yacht), path(yacht_xlsx)
    path process_sourmash_results_script
    path process_yacht_results_script
    path concat_yacht_xlsx_script
    path merged_yacht_sourmash_script
    path yacht_representative_script, stageAs: 'yacht_representative.py' // imported by merged_yacht_sourmash.py
    path yacht_config // YACHT *_config.json (--yacht_database): maps gather genomes YACHT dereplicated away

    output:
    tuple val(meta), path("final_results"), emit: final_results
    path "versions.yml", emit: versions
    path "temp_yacht_results", optional: true

    script:
    def py_args_script1 = task.ext.py_args_script1 ?: ''
    def py_args_script2 = task.ext.py_args_script2 ?: ''
    def py_args_script3 = task.ext.py_args_script3 ?: ''
    def py_args_script4 = task.ext.py_args_script4 ?: ''
    // module-managed arguments of merged_yacht_sourmash.py
    def reserved = ['--yacht_config']
    def overridden = py_args_script4.tokenize().findAll { arg -> reserved.any { flag -> arg == flag || arg.startsWith("${flag}=") } }
    if (overridden) {
        error("PROCESS_READBASED_RESULTS: ext.py_args_script4 cannot set the module-managed argument(s) ${overridden.join(', ')}; use --yacht_database")
    }
    """
    mkdir -p final_results
    mkdir -p temp_text_files
    mkdir -p temp_yacht_results

    # Decompress and copy the gather CSV file
    if [[ ${gather_csv} == *.gz ]]; then
        gunzip -c ${gather_csv} > temp_text_files/sourmash_gather_withrocksdb.csv
    else
        cp ${gather_csv} temp_text_files/sourmash_gather_withrocksdb.csv
    fi

    cp ${yacht_xlsx} temp_yacht_results/

    python ${process_sourmash_results_script} \\
        -i temp_text_files/sourmash_gather_withrocksdb.csv \\
        -o temp_text_files/sourmash_mergedresults.csv \\
        $py_args_script1

    python ${process_yacht_results_script} \\
        -d temp_yacht_results \\
        $py_args_script2

    python ${concat_yacht_xlsx_script} \\
        -d temp_yacht_results \\
        $py_args_script3

    python ${merged_yacht_sourmash_script} \\
        -d1 final_results \\
        -d2 temp_text_files \\
        -d3 temp_yacht_results \\
        --yacht_config ${yacht_config} \\
        $py_args_script4

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
        pandas: \$(python -c 'import pandas; print(pandas.__version__)')
        openpyxl: \$(python -c 'import openpyxl; print(openpyxl.__version__)')
        gzip: \$(gzip --version 2>&1 | head -n 1 | awk '{print \$NF}')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id ?: 'results'
    """
    mkdir -p final_results
    touch final_results/merged_sourmash_yacht.csv
    touch final_results/summary_${prefix}.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: "stub_version"
    END_VERSIONS
    """
}
