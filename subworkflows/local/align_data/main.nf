//
// Subworkflow for aligning reads to a reference genome using BWA mem
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/* 
 * Modules 
 */ 
include { BWAMEM3_INDEX                 } from '../../../modules/nf-core/bwamem3/index/main'
include { BWAMEM3_MEM                   } from '../../../modules/nf-core/bwamem3/mem/main'
include { BOWTIE2_BUILD                 } from '../../../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN                 } from '../../../modules/nf-core/bowtie2/align/main'
include { STAR_GENOMEGENERATE           } from '../../../modules/nf-core/star/genomegenerate/main'
include { STAR_ALIGN                    } from '../../../modules/nf-core/star/align/main'
include { HISAT2_EXTRACTSPLICESITES     } from '../../../modules/nf-core/hisat2/extractsplicesites/main'
include { HISAT2_BUILD                  } from '../../../modules/nf-core/hisat2/build/main'
include { HISAT2_ALIGN                  } from '../../../modules/nf-core/hisat2/align/main'
include { SAMTOOLS_VIEW as FILTER_STAR  } from '../../../modules/nf-core/samtools/view/main'
include { SAMTOOLS_VIEW as FILTER_HISAT } from '../../../modules/nf-core/samtools/view/main'
include { FILTER_TIE_BREAKERS           } from '../../../modules/local/linux/filter_tie_breakers/main'
include { SAMTOOLS_VIEW as FINAL_FILTER } from '../../../modules/nf-core/samtools/view/main'

/* 
 * Subworkflows
 */

/* 
 * Functions
 */ 
include { validateEmptyFiles  } from '../../../subworkflows/local/utils_nfcore_epigenator_pipeline'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ALIGN_DATA {

    take:
    data                        // channel: [meta, [data files]]
    fasta                       // channel: [meta, fasta file]
    gtf                         // channel: [meta, gtf file]
    aligner                     // String
    hisat_max_memory            // Integer

    main:

    def ch_multiqc_files = channel.empty()

    if (aligner == "bwa"){
        // 
        // MODULE: Run BWAMEM3_INDEX
        // 
        bwa_index = validateEmptyFiles(BWAMEM3_INDEX(fasta).index)

        // 
        // MODULE: Run BWAMEM3_MEM
        //     
        bam_files = validateEmptyFiles(BWAMEM3_MEM(data, bwa_index.collect(), fasta.collect(), false).aligned)
            .map{meta, bam -> [meta + ["aligner":"bwa"], bam]}

    } else if (aligner == "bowtie"){
        // 
        // MODULE: Run BOWTIE2_BUILD
        //
        bowtie_index = BOWTIE2_BUILD(fasta).index

        // 
        // MODULE: Run BOWTIE2_ALIGN
        //
        bowtie = BOWTIE2_ALIGN(data, bowtie_index.collect(), fasta.collect(), false, false)

        bam_files = validateEmptyFiles(bowtie.bam)
            .map{meta, bam -> [meta + ["aligner":"bowtie2"], bam]}

    } else if (aligner == "star"){
        // 
        // MODULE: Run STAR_GENOMEGENERATE
        //
        star_index = STAR_GENOMEGENERATE(fasta, gtf).index

        // 
        // MODULE: Run STAR_ALIGN
        //
        star = STAR_ALIGN(data, star_index.collect(), gtf.collect(), false)

        bam_files = validateEmptyFiles(star.bam)

        prefiltering = bam_files.map{meta, files -> [meta, files, []]}

        // 
        // MODULE: Run SAMTOOLS_VIEW
        //
        bam_files = validateEmptyFiles(FILTER_STAR(prefiltering, [[],[],[]], [[],[]], [[],[]], []).bam)
            .map{meta, bam -> [meta + ["aligner":"star"], bam]}

    } else if (aligner == "hisat"){

        // 
        // MODULE: Run HISAT2_EXTRACTSPLICESITES
        //
        splicesites = validateEmptyFiles(HISAT2_EXTRACTSPLICESITES(gtf).txt)

        reference = fasta
            .combine(gtf.map{_meta, f -> f})
            .combine(splicesites.map{_meta, f -> f})
        
        // 
        // MODULE: Run HISAT2_BUILD
        //
        hisat_index = HISAT2_BUILD(reference, hisat_max_memory).index

        // 
        // MODULE: Run HISAT2_ALIGN
        //
        hisat = HISAT2_ALIGN(data, hisat_index.collect(), splicesites.collect(), false)

        bam_files = validateEmptyFiles(hisat.bam)

        prefiltering = bam_files.map{meta, files -> [meta, files, []]}

        // 
        // MODULE: Run SAMTOOLS_VIEW
        //
        bam_files = validateEmptyFiles(FILTER_HISAT(prefiltering, [[],[],[]], [[],[]], [[],[]], []).bam)
            .map{meta, bam -> [meta + ["aligner":"hisat2"], bam]}

    } else {
        bam_files = channel.empty()
    }

    strict_bam_files = validateEmptyFiles(FILTER_TIE_BREAKERS(bam_files).bam).map{meta, files -> [meta, files, []]}
    final_bam = validateEmptyFiles(FINAL_FILTER(strict_bam_files, [[],[],[]], [[],[]], [[],[]], []).bam)

    emit:
    aligned_bam = final_bam      // channel: [meta, bam]
    logs = ch_multiqc_files      // channel: Allignment statistics for multiQC

}