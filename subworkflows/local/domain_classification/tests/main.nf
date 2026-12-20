#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Every bin must keep its identity through the steps that match bins by file name.
 * Real tools, no database. tests/bin links to the pipeline bin/ (domain_classification.R).
 *
 *   nextflow run <repo>/subworkflows/local/domain_classification/tests/main.nf -with-singularity
 *
 * Bins 1, 10 and 11 of one sample check exact names ("<prefix>.1*" matched all three). Bin 1 holds only contigs below Tiara's
 * minimum length, so it is 'unknown' while 10 and 11 are prokaryotic.
 */

include { ADJUST_MAXBIN2_EXT as ADJUST_VAMB_EXT } from '../../../../modules/local/adjust_maxbin2_ext/main'
include { ADJUST_MAXBIN2_EXT                    } from '../../../../modules/local/adjust_maxbin2_ext/main'
include { CREATE_BINS_CSV as CSV_FROM_FILES     } from '../../../../modules/local/sourmash/createbinscsv/main'
include { CREATE_BINS_CSV as CSV_FROM_FOLDER    } from '../../../../modules/local/sourmash/createbinscsv/main'
include { RENAME_PREBINREFINE                   } from '../../../../modules/local/rename/prebinrefine/main'
include { DOMAIN_CLASSIFICATION                 } from '../main'
include { sortByName                            } from '../../utils_microcosm/main'

process MAKE_BINS {
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"

    input:
    path genome

    output:
    path 'assembly.fa.gz'  , emit: assembly
    path 'vamb/*.fna.gz'   , emit: vamb
    path 'maxbin2/*.fasta.gz', emit: maxbin2
    path 'metabat2/*.fa.gz', emit: metabat2
    path 'folder'          , emit: folder

    script:
    """
    mkdir vamb maxbin2 metabat2 folder
    gzip -dc ${genome} | grep -v '>' | tr -d '\\n' > seq.txt
    contig() { # name start length
        echo ">\$1"
        cut -c \$2-\$((\$2 + \$3 - 1)) seq.txt
    }
    P=MEGAHIT-VAMB-s1
    { contig k1 1 1500; contig k2 5001 1600; }            > vamb/\$P.1.fna
    { contig k10 100001 20000; contig k11 200001 15000; } > vamb/\$P.10.fna
    contig k12 300001 20000                               > vamb/\$P.11.fna
    contig k20 400001 20000                               > maxbin2/MEGAHIT-MaxBin2-s1.001.fasta
    contig k30 500001 20000                               > metabat2/MEGAHIT-MetaBAT2-s1.1.fa
    contig k31 600001 20000                               > metabat2/MEGAHIT-MetaBAT2-s1.unbinned.1.fa
    cat vamb/* maxbin2/* metabat2/*                       > assembly.fa
    for ext in fa fasta fna fas; do cp metabat2/MEGAHIT-MetaBAT2-s1.1.fa folder/\$ext.1.\$ext; cp folder/\$ext.1.\$ext folder/\$ext.2.\$ext; gzip folder/\$ext.2.\$ext; done
    gzip assembly.fa vamb/* maxbin2/* metabat2/*
    """
}

def expect(label, actual, wanted) {
    if (actual != wanted) {
        error("BIN_NAMES_TEST ${label}: expected ${wanted}, got ${actual}")
    }
    return "BIN_NAMES_TEST ${label} OK"
}

def csvNames(csv) {
    return csv.readLines().drop(1).collect { line -> line.tokenize(',')[0] }.sort()
}

workflow {
    main:
    MAKE_BINS(file("${projectDir}/../../../../test_data/bacterial_genomes/ecoli_K12.fasta.gz", checkIfExists: true))
    def meta = [id: 's1', assembler: 'MEGAHIT']
    def vamb = ['MEGAHIT-VAMB-s1.1', 'MEGAHIT-VAMB-s1.10', 'MEGAHIT-VAMB-s1.11']
    def metabat2 = ['MEGAHIT-MetaBAT2-s1.1', 'MEGAHIT-MetaBAT2-s1.unbinned.1']
    def all_names = (vamb + metabat2 + ['MEGAHIT-MaxBin2-s1.001']).sort()

    // every binner extension becomes .fa.gz
    ADJUST_VAMB_EXT(MAKE_BINS.out.vamb.map { bins -> [meta + [binner: 'VAMB'], bins] })
    ADJUST_MAXBIN2_EXT(MAKE_BINS.out.maxbin2.map { bins -> [meta + [binner: 'MaxBin2'], bins] })
    ch_groups = ADJUST_VAMB_EXT.out.renamed_bins
        .mix(ADJUST_MAXBIN2_EXT.out.renamed_bins)
        .mix(MAKE_BINS.out.metabat2.map { bins -> [meta + [binner: 'MetaBAT2'], bins] })
    ch_bins = ch_groups.transpose()
    ch_bins.map { _meta, bin -> bin.name }.collect().view { names -> expect('extensions', names.sort(), all_names.collect { name -> name + '.fa.gz' }) }

    // names before refinement, including contigs split from the MetaBAT2 unbinned file
    RENAME_PREBINREFINE(ch_groups)
    RENAME_PREBINREFINE.out.renamed_bins.transpose().map { _meta, bin -> bin.name }.collect()
        .view { names -> expect('prebinrefine', names.sort(), all_names.collect { name -> name.replace('-s1.', 'Refined-s1.') + '.fa.gz' }.sort()) }

    // sourmash manifest, from files and from a folder
    CSV_FROM_FILES(ch_bins.map { _meta, bin -> bin }.collect().map { bins -> [meta, sortByName(bins)] })
    CSV_FROM_FILES.out.bins_csv.view { _meta, csv -> expect('csv from files', csvNames(csv), all_names) }
    CSV_FROM_FOLDER(MAKE_BINS.out.folder.map { folder -> [meta, folder] })
    CSV_FROM_FOLDER.out.bins_csv.view { _meta, csv ->
        expect('csv from folder', csvNames(csv), ['fa', 'fas', 'fasta', 'fna'].collectMany { ext -> ["${ext}.1".toString(), "${ext}.2".toString()] })
    }

    // Tiara domains: each bin once, with its own domain
    DOMAIN_CLASSIFICATION(
        MAKE_BINS.out.assembly.map { assembly -> [meta, assembly] },
        ch_bins.map { meta_bin, bin -> [meta_bin + [refinement: 'unrefined'], bin] }
    )
    DOMAIN_CLASSIFICATION.out.classified_bins
        .map { meta_bin, bin -> "${bin.name - '.fa.gz'}=${meta_bin.domain}".toString() }
        .collect()
        .view { rows -> expect('domains', rows.sort(), all_names.collect { name -> "${name}=${name == 'MEGAHIT-VAMB-s1.1' ? 'unknown' : 'prokarya'}".toString() }.sort()) }
    DOMAIN_CLASSIFICATION.out.bin_classifications
        .view { _meta, tsv -> expect('Tiara table', tsv.readLines().drop(1).collect { line -> line.tokenize('\t')[0] }.sort(), all_names) }
}
