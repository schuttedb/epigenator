//
// Subworkflow for aligning Protein-DNA Interaction reads (e.g. CHIP-seq, CUT&RUN and CUT&TAG) and calculating alignment statistics
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/* 
 * Modules 
 */ 
include { SAMTOOLS_FAIDX                  } from '../../../modules/nf-core/samtools/faidx/main'
include { BEDTOOLS_INTERSECT              } from '../../../modules/nf-core/bedtools/intersect/main'
include { SAMTOOLS_VIEW_COUNT             } from '../../../modules/local/linux/samtools/view_count/main'
include { PICARD_MARKDUPLICATES           } from '../../../modules/nf-core/picard/markduplicates/main'
include { DEEPTOOLS_BAMCOVERAGE as BIGWIG } from '../../../modules/nf-core/deeptools/bamcoverage/main'
include { PICARD_ADDORREPLACEREADGROUPS   } from '../../../modules/nf-core/picard/addorreplacereadgroups'

/* 
 * Subworkflows
 */
include { BAM_SORT_STATS_SAMTOOLS } from '../../nf-core/bam_sort_stats_samtools/main'

/* 
 * Functions
 */ 
include { validateEmptyFiles } from '../../../subworkflows/local/utils_nfcore_epigenator_pipeline'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow BAM_STATS {

    take:
    bam_files           // channel: [meta, bam files]
    fasta               // channel: [meta, fasta file]
    blacklist           // channel: [meta, blacklist file]
    blacklist_provided  // boolean
    mark_dups           // boolean
    bigwigs             // boolean

    main:

    def ch_multiqc_files = channel.empty()

    fa_for_index = fasta.map{meta, fasta_file -> [meta, fasta_file, []]} 

    // 
    // MODULE: Run SAMTOOLS_FAIDX
    //
    faidx = SAMTOOLS_FAIDX(fa_for_index, blacklist_provided ? blacklist : [])
    fa = fasta.join(validateEmptyFiles(faidx.fai)).collect()

    if (blacklist_provided){
        blacklist_file = blacklist.map{_meta, bl_file -> [bl_file]}
        for_blacklist_filtering = bam_files.combine(blacklist_file)

        // 
        // MODULE: Run BEDTOOLS_INTERSECT
        // 
        bam_files = validateEmptyFiles(BEDTOOLS_INTERSECT(for_blacklist_filtering, validateEmptyFiles(faidx.sizes).collect()).intersect)
    }

    // 
    // SUBWORKFLOW: Run BAM_SORT_STATS_SAMTOOLS
    //
    bsss = BAM_SORT_STATS_SAMTOOLS(bam_files, fa)
    bsss_bam = bsss.bam

    ch_multiqc_files = ch_multiqc_files.mix(bsss.stats.map{ _meta, file -> file })
    ch_multiqc_files = ch_multiqc_files.mix(bsss.flagstat.map{ _meta, file -> file })
    ch_multiqc_files = ch_multiqc_files.mix(bsss.idxstats.map{ _meta, file -> file })

    if (mark_dups){
        updated = PICARD_ADDORREPLACEREADGROUPS(bsss_bam, [[], [], []]).bam
        picard = PICARD_MARKDUPLICATES(updated, [[], [], []])

        bsss_bam = validateEmptyFiles(picard.bam)
        aligned = bsss_bam.join(validateEmptyFiles(picard.bai))

        ch_multiqc_files = ch_multiqc_files.mix(picard.metrics.map{_meta, metrics -> metrics})
    } else {
        aligned = validateEmptyFiles(bsss.bam).join(validateEmptyFiles(bsss.index))
    }

    count = SAMTOOLS_VIEW_COUNT(validateEmptyFiles(bsss_bam)).count
    
    aligned = aligned.join(count)
        .map{meta, bam_file, index, counts -> 
            if (counts.toFloat() != 0){
                return [meta + [counts:counts.toFloat()], bam_file, index]
            } else {
                return [meta + [counts:counts.toFloat()] + [empty:true], bam_file, index]
            }
        }

    validateEmptyFiles(aligned.map{meta, bam_file, _index -> [meta, bam_file]})

    if (bigwigs){
        BIGWIG(aligned, [], [], [[],[]])
    }

    emit:
    stats = ch_multiqc_files    // channel: alignement statistics for multiqc
    aligned_bam = aligned       // channel: [meta, bam, index]

}