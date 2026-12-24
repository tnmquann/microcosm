// Aligner index of the CARD reference that RGI bwt uses (--rgi_aligner, --rgi_include_wildcard, --rgi_include_other_models).
// Built once per run: RGI itself builds a missing index inside the database folder, once per sample and at the same time.
// Writes an empty folder when the database already has a complete index.
process RGI_BWT_INDEX {
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container 'community.wave.seqera.io/library/rgi_aria2:a94e11e18f7348f4'

    input:
    path db // RGI database directory (read only)

    output:
    path "bwt_index", emit: index
    tuple val("${task.process}"), val('rgi'), eval("rgi main --version"), emit: versions_rgi, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // same ext.args as RGI_BWT
    def args = (task.ext.args ?: '').tokenize(' =')
    def aligner_flag = args.findLastIndexOf { arg -> arg in ['-a', '--aligner'] }
    def aligner = aligner_flag >= 0 ? args[aligner_flag + 1] : 'kma'
    def reference = "card${'--include_wildcard' in args ? '_wildcard' : ''}_reference${'--include_other_models' in args ? '_all' : ''}"
    def suffixes = [
        kma: '.comp.b .length.b .seq.b .name',
        bowtie2: '.1.bt2 .2.bt2 .3.bt2 .4.bt2 .rev.1.bt2 .rev.2.bt2',
        bwa: '.amb .ann .bwt .pac .sa'
    ][aligner]
    if (!suffixes) {
        error("Unsupported --rgi_aligner '${aligner}'. Use kma, bowtie2 or bwa.")
    }
    def build = [
        kma: "kma index -i reference.fasta -o bwt_index/${reference}/kma",
        bowtie2: "bowtie2-build --quiet --threads ${task.cpus} reference.fasta bwt_index/${reference}/bowtie2",
        bwa: "bwa index -p bwt_index/${reference}/bwa reference.fasta"
    ][aligner]
    """
    is_complete() {
        for suffix in ${suffixes}; do
            [ -s "\$1/${aligner}\${suffix}" ] || return 1
        done
    }

    mkdir -p bwt_index
    if is_complete "${db}/localDB/bwt/${reference}"; then
        echo "The database has a complete ${aligner} index for ${reference}"
    else
        ln -s "\$(realpath ${db}/localDB/${reference}.fasta)" reference.fasta
        mkdir -p bwt_index/${reference}
        ${build}
        is_complete "bwt_index/${reference}" || { echo "ERROR: ${aligner} index of ${reference} is incomplete" >&2; exit 1; }
    fi
    """

    stub:
    """
    mkdir -p bwt_index
    """
}
