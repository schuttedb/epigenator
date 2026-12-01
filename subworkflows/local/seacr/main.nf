//
// Subworkflow for performing peak calling using SEACR
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/* 
 * Modules 
 */ 
include { SEACR_CALLPEAK                    } from '../../../modules/nf-core/seacr/callpeak/main'
include { DEEPTOOLS_BAMCOVERAGE as BEDGRAPH } from '../../../modules/nf-core/deeptools/bamcoverage/main'
include { AWK as REMOVE_ZEROES              } from '../../../modules/local/linux/awk/main'
include { SORT as SORT_BEDGRAPH             } from '../../../modules/local/linux/sort/main'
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

workflow SEACR {

    take:
    bam                 // channel: [meta, bam files, bam index]
    controls_present    // boolean
    threshold           // integer

    main:

    if (controls_present == true){
        bam = bam.map{ meta, bam_file, index -> [[meta.condition, meta.group], meta, bam_file, index]}
        
        control_ch = bam
            .filter{ _condition, meta, _bam_file, _index -> meta.target == "control"}
            .map{category, meta, _bam_file, _index -> [category, meta.spike_in_counts]}

        crossed_ch = control_ch
            .combine(bam, by:0)
            .map{_category, control_spike_in_counts, meta, bam_file, index ->
                [meta + [scale_factor: control_spike_in_counts/meta.spike_in_counts] + [format:"bedgraph"], bam_file, index]
            }

        // 
        // MODULE: Run DEEPTOOLS_BAMCOVERAGE
        //
        bedgraph = validateEmptyFiles(BEDGRAPH(crossed_ch, [], [], [[],[]]).bedgraph)
        filtered_bedgraph = validateEmptyFiles(REMOVE_ZEROES(bedgraph).awk)
        sorted_bedgraph = SORT_BEDGRAPH(filtered_bedgraph).sorted
        combined_bedgraph = combineExperimentsWithControls(sorted_bedgraph)

        seacr_threshold = 1

    } else {
        bam = bam.map{meta, bam_file, index -> [meta + ["scale_factor":1], bam_file, index]}
        bedgraph = validateEmptyFiles(BEDGRAPH(bam, [], [], [[],[]]).bedgraph)
        filtered_bedgraph = validateEmptyFiles(REMOVE_ZEROES(bedgraph).awk)
        sorted_bedgraph = SORT_BEDGRAPH(filtered_bedgraph).sorted
        combined_bedgraph = validateEmptyFiles(sorted_bedgraph)
            .map{ meta, bg -> [meta, bg, []]}
        seacr_threshold = threshold
    }


    // 
    // MODULE: Run SEACR_CALLPEAK
    //
    seacr = validateEmptyFiles(SEACR_CALLPEAK(combined_bedgraph, seacr_threshold).bed)

    
    emit:
    peaks = seacr       // channel: [meta, bed files]

}