process YACHT_RUN_SINGLESKETCH {
    tag "Running YACHT on ${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "community.wave.seqera.io/library/sourmash_yacht_pandas_sourmash_plugin_branchwater:f5cacb08e855b10c"

    input:
    tuple val(meta), path(sig_file)  // Single signature file
    path yacht_database_json

    output:
    tuple val(meta), path("yacht_results/${meta.id}_yacht.xlsx"), emit: yacht_xlsx, optional: true
    tuple val(meta), path("no_yacht_match.txt"), emit: no_match, optional: true // no database genome in the sample
    path "versions.yml", emit: versions

    script:
    def prefix = task.ext.prefix ?: meta.id ?: 'yacht'
    def args = task.ext.args ?: ''
    """
    mkdir -p yacht_results
    
    # Run YACHT directly on the signature file
    yacht run \\
        --json ${yacht_database_json} \\
        --sample_file ${sig_file} \\
        --num_threads ${task.cpus} \\
        --significance 0.99 \\
        --min_coverage_list 1 0.5 0.1 0.05 0.01 \\
        --out yacht_results/${prefix}_yacht.xlsx \\
        $args 2> >(tee yacht.log >&2) || yacht_status=\$?

    # YACHT stops with an error when the sample shares no k-mer with any database genome (e.g. a low-depth sample):
    # skip this sample instead of stopping the run. Any other error still fails the task.
    if [ "\${yacht_status:-0}" -ne 0 ]; then
        sleep 1 # let tee finish writing the log
        if grep -q "Multisearch file is empty" yacht.log; then
            echo "WARNING: no genome of the YACHT database in ${prefix}: no YACHT result" | tee no_yacht_match.txt >&2
        else
            exit "\${yacht_status}"
        fi
    fi

    # Cleanup intermediate files
    find . -type d -name "*intermediate_files" -exec rm -rf {} +

    # Correct version extraction for YACHT
    YACHT_VERSION=\$(yacht --version | grep -oP '(?<=version )[^ ]+(?= )')
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        yacht: "\$YACHT_VERSION"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id ?: 'yacht'
    """
    mkdir -p yacht_results
    touch yacht_results/${prefix}_yacht.xlsx
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        yacht: "stub_version"
    END_VERSIONS
    """
}
