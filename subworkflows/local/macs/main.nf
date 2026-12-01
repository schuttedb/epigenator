//
// Subworkflow for performing peak calling using MACS
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/* 
 * Modules 
 */ 
include { MACS3_CALLPEAK                 } from '../../../modules/nf-core/macs3/callpeak/main'
include { KHMER_UNIQUEKMERS              } from '../../../modules/nf-core/khmer/uniquekmers/main'

/* 
 * Subworkflows 
 */


/* 
 * Functions
 */ 
include { validateEmptyFiles             } from '../../../subworkflows/local/utils_nfcore_epigenator_pipeline'
include { combineExperimentsWithControls } from '../../../subworkflows/local/utils_nfcore_epigenator_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow MACS {

    take:
    bam                // channel: [meta, bam files, bam index]
    effective_gsize    // string
    kmer_size          // integer
    fasta              // channel: [meta, spike-in fasta file]
    check_controls     // boolean

    main:

    bam = bam.map{meta, bam_file, _index -> [meta, bam_file]}

    if (check_controls == true){
        combined_bam = combineExperimentsWithControls(bam)
    } else{
        combined_bam = bam.map{meta, bam_files -> [meta, bam_files, []]}
    }

    // 
    // MODULE: Run KHMER_UNIQUEKMERS
    //
    if (!effective_gsize){
        gsize = KHMER_UNIQUEKMERS(fasta, kmer_size)
        effective_gsize = gsize.kmers
            .map{_meta, file -> file}
            .splitText()
            .map{file -> file.trim()}
            .first()
    }

    // 
    // MODULE: Run MACS3_CALLPEAK
    //
    macs3 = validateEmptyFiles(MACS3_CALLPEAK(combined_bam, effective_gsize).peak)

    emit:
    peaks = macs3    // channel: [meta, peak files]

}