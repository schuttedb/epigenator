//
// Subworkflow for analysing Protein-DNA Interaction data (e.g. CHIP-seq, CUT&RUN and CUT&TAG)
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/* 
 * Modules 
 */ 
include { DEEPTOOLS_PLOTFINGERPRINT                  } from '../../../modules/nf-core/deeptools/plotfingerprint/main'
include { CONSENSUS_PEAKS                            } from '../../../modules/local/python/consensus_peaks'
include { SUBREAD_FEATURECOUNTS                      } from '../../../modules/nf-core/subread/featurecounts/main'
include { SAMPLESHEET as CONSENSUS_SAMPLESHEET       } from '../../../modules/local/linux/samplesheet_create'
include { SAMPLESHEET as PYDESEQ2_SAMPLESHEET        } from '../../../modules/local/linux/samplesheet_create'
include { PYDESEQ2                                   } from '../../../modules/local/python/pydeseq2'
include { TXDBMAKER                                  } from '../../../modules/local/r/txdbmaker'
include { CHIPSEEKER as CHIPSEEKER_SIGNIFICANT       } from '../../../modules/local/r/chipseeker'
include { CHIPSEEKER as CHIPSEEKER_BACKGROUND        } from '../../../modules/local/r/chipseeker'
include { GENEFORMATTER as GENEFORMATTER_SIGNIFICANT } from '../../../modules/local/python/geneformatter'
include { GENEFORMATTER as GENEFORMATTER_BACKGROUND  } from '../../../modules/local/python/geneformatter'

/* 
 * Subworkflows 
 */
include { ALIGN_DATA as ALIGN_DATA_TO_REFERENCE      } from '../../../subworkflows/local/align_data'
include { ALIGN_DATA as ALIGN_DATA_TO_SPIKE_IN       } from '../../../subworkflows/local/align_data'
include { BAM_STATS as BAM_STATS_REFERENCE           } from '../../../subworkflows/local/bam_stats'
include { BAM_STATS as BAM_STATS_SPIKE_IN            } from '../../../subworkflows/local/bam_stats'
include { SEACR                                      } from '../../../subworkflows/local/seacr'
include { MACS                                       } from '../../../subworkflows/local/macs'

/* 
 * Functions
 */ 
include { validateEmptyFiles                         } from '../../../subworkflows/local/utils_nfcore_epigenator_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ANALYSE_DATA {

    take:
    data                        // channel: [meta, [data files]]
    bams                        // channel: [meta, bam, index]
    counts                      // channel: [meta, counts]
    fasta                       // channel: [meta, fasta file]
    gtf                         // channel: [meta, annotation file]
    annotation_index            // channel: [meta, annotation index file]
    blacklist                   // channel: [meta, blacklist file]
    blacklist_provided          // boolean
    spike_in                    // boolean
    spike_in_fasta              // channel: [meta, spike-in fasta file]
    spike_in_gtf                // channel: [meta, spike-in gtf file]
    consensus_peaks             // channel: [meta, consensus peak file]
    hisat_max_memory            // integer
    aligner                     // string
    controls_present            // boolean
    peak_caller                 // string
    effective_gsize             // string
    kmer_size                   // integer
    seacr_threshold             // integer
    mark_dups                   // boolean
    bigwigs                     // boolean
    deeptools_stats             // boolean
    pydeseq2_norm               // string
    skip_alignment              // boolean
    skip_bamstats               // boolean
    skip_peak_calling           // boolean
    skip_featurecounts          // boolean
    skip_pydeseq2               // boolean
    skip_chipseeker             // boolean

    main:

    def ch_multiqc_files = channel.empty()
    def bam_files = channel.empty()
    def combined_bam_consensus = channel.empty()
    def feature_counts = channel.empty()
    def corrected = channel.empty()

    if (!skip_alignment){
        // 
        // SUBWORKFLOW: Run ALIGN_BWA
        // 
        adr = ALIGN_DATA_TO_REFERENCE(
            data, 
            fasta, 
            gtf, 
            aligner, 
            hisat_max_memory
            )

        reference_aligned = adr.aligned_bam
        ch_multiqc_files = ch_multiqc_files.mix(adr.logs)
    } else {
        reference_aligned = validateEmptyFiles(bams.map{meta, bam -> [meta, bam[0]]})
    }

    if (!skip_bamstats){
        // 
        // SUBWORKFLOW: Run BAM_STATS
        // 
        reference_bam_stats = BAM_STATS_REFERENCE(reference_aligned, fasta, blacklist, blacklist_provided, mark_dups, bigwigs)

        bam_files = reference_bam_stats.aligned_bam
        bam_files = bam_files.map{ meta, bam, index -> [meta + [spike_in_counts: 1], bam, index]}
        
        ch_multiqc_files = ch_multiqc_files.mix(reference_bam_stats.stats)
    } else {
        bam_files = channel.empty()
    }
    
    if (spike_in){
        data = data.map{meta, data_files -> 
            [
                meta + [id:"${meta.id}_spike_in"] + [original_id:meta.id],
                data_files
            ]
        }
        if (!skip_alignment){
            // 
            // SUBWORKFLOW: Run ALIGN_BWA
            // 
            adsi = ALIGN_DATA_TO_SPIKE_IN(
                data, 
                spike_in_fasta, 
                spike_in_gtf, 
                aligner, 
                hisat_max_memory
                )

            spike_in_aligned = adsi.aligned_bam
            ch_multiqc_files = ch_multiqc_files.mix(adsi.logs)
        } else {
            spike_in_aligned = validateEmptyFiles(bams.map{meta, bam -> 
                [
                    meta + [id:"${meta.id}_spike_in"] + [original_id:meta.id], 
                    meta.spike_in? bam[1]: error("Spike-in bam file was not provided for sample ${meta.id}")
                ]
            })
        }

        if (!skip_bamstats){
            // 
            // SUBWORKFLOW: Run BAM_STATS
            //
            spike_in_bam_stats = BAM_STATS_SPIKE_IN(spike_in_aligned, spike_in_fasta, [], false, mark_dups, false)
            ch_multiqc_files = ch_multiqc_files.mix(spike_in_bam_stats.stats)

            spiked_in = spike_in_bam_stats.aligned_bam
            spiked_in = spiked_in.map{ meta, bam, index -> [meta.original_id, meta, bam, index]}
            bam_files = bam_files.map{ meta, bam, index -> [meta.id, meta, bam, index]}

            bam_files = bam_files.join(spiked_in)
            bam_files = bam_files.map{ _id, meta1, bam1, index1, meta2, _bam2, _index2 -> [meta1 + [spike_in_counts: meta2.counts], bam1, index1] }
        } else {
            bam_files = channel.empty()
        }
    }

    if (skip_peak_calling){
        consensus = consensus_peaks.map{_meta, consensus_file -> [consensus_file]}
        bam_files = bam_files
            .filter{ meta, _bam_file, _index -> meta.target != "control"}
            .map{meta, bam, _index -> [meta, bam]}
        combined_bam_consensus = bam_files.combine(consensus)
    } else {
        if (deeptools_stats){
            combined_bam = bam_files
                .map{meta, bam, index -> [meta.condition, meta.single_end, bam, index]}
                .groupTuple()
                .map{condition, single_end, bam, index -> [[id: condition, single_end:single_end[0]], bam, index]}

            // 
            // MODULE: Run DEEPTOOLS_PLOTFINGERPRINT
            //
            DEEPTOOLS_PLOTFINGERPRINT(combined_bam)
        }
        // 
        // SUBWORKFLOW: Run SEACR or MACS
        //

        if (peak_caller == "seacr"){
            peaks = SEACR(bam_files, controls_present, seacr_threshold).peaks
        } else if (peak_caller == "macs"){
            peaks = MACS(bam_files, effective_gsize, kmer_size, fasta, controls_present).peaks
        } else if (peak_caller == "both"){
            peaks = channel.empty()
            peaks = peaks.mix(SEACR(bam_files, controls_present, seacr_threshold).peaks, MACS(bam_files, effective_gsize, kmer_size, fasta, controls_present).peaks)
        } else {
            seperate_methods = bam_files.branch { meta, _bam, _index ->
                seacr: meta.method == "cutandrun"
                macs: true
            }
            peaks = channel.empty()
            peaks = peaks.mix(SEACR(seperate_methods.seacr, controls_present, seacr_threshold).peaks, MACS(seperate_methods.macs, effective_gsize, kmer_size, fasta, controls_present).peaks)
        }

        combined_peak_records = peaks.map{meta, peak_file -> [[id:meta.target], [meta.id, meta.method,meta.target, meta.condition, meta.group, meta.replicate, peak_file]]}.groupTuple()
        combined_peaks = peaks.map{meta, peak_file -> [[id:meta.target], peak_file]}.groupTuple()
        consensus_samplesheet_ch = validateEmptyFiles(CONSENSUS_SAMPLESHEET(combined_peak_records, "id,method,target,condition,group,replicate,files").samplesheet)
            .join(combined_peaks)
        // 
        // MODULE: Run CREATE_CONSENSUS_PEAK_FILES
        //
        consensus_peaks = CONSENSUS_PEAKS(consensus_samplesheet_ch)
        consensus_peak_files = validateEmptyFiles(consensus_peaks.peaks)
            .map{meta, saf_file -> [meta.id, saf_file]}


        bam_files = bam_files
            .filter{ meta, _bam_file, _index -> meta.target != "control"}
            .map{meta, bam, _index -> [meta.target, meta, bam]}

        combined_bam_consensus = consensus_peak_files
            .cross(bam_files)
            .map{consensus_file, bam -> [bam[1], bam[2], consensus_file[1]]}
    }
    
    if (!skip_featurecounts){
        // 
        // MODULE: Run SUBREAD_FEATURECOUNTS
        //
        feature_counts = SUBREAD_FEATURECOUNTS(combined_bam_consensus)
        quantified = validateEmptyFiles(feature_counts.counts)

        ch_multiqc_files = ch_multiqc_files.mix(feature_counts.summary.map{_meta, summary -> [summary]})
    } else {
        quantified = validateEmptyFiles(counts)
    }

    if (!skip_pydeseq2){
        grouped_quantified = quantified
            .map{meta, quantified_files -> [[id:meta.target, empty:meta.empty], [meta.id, meta.method, meta.target, meta.condition, meta.group, meta.replicate, meta.counts, meta.spike_in_counts, quantified_files]]}
            .groupTuple()
        
        grouped_files = quantified
            .map{meta, quantified_files -> [[id:meta.target, empty:meta.empty], quantified_files]}
            .groupTuple()

        samplesheet_ch = validateEmptyFiles(PYDESEQ2_SAMPLESHEET(grouped_quantified, "id,method,target,condition,group,replicate,counts,spike_in_counts,files").samplesheet)
            .join(grouped_files)

        // 
        // MODULE: Run PYDESEQ2
        //

        pydeseq2 = PYDESEQ2(samplesheet_ch, pydeseq2_norm)
        diffresults = validateEmptyFiles(
            pydeseq2
            .diffresults
            .flatMap{_meta, diffresults -> diffresults}
            .map{diffresult -> [[id:diffresult.baseName, comparison: diffresult.simpleName, target: file(file(diffresult.baseName).baseName).extension, content: 'significant', empty: false], diffresult]}
            )
        
        background = validateEmptyFiles(
            pydeseq2
            .background
            .flatMap{_meta, bg -> bg}
            .map{bg -> [[id:bg.baseName, comparison: bg.simpleName, target: file(file(bg.baseName).baseName).extension, content: 'background', empty: false], bg]}
        )
    
        if (skip_chipseeker){
            annotated = diffresults
            bg_annotated = background
        } else {

            // 
            // MODULE: Run TXDBMAKER
            //
            txdb = validateEmptyFiles(TXDBMAKER(gtf).txdb).collect()

            // 
            // MODULE: Run CHIPSEEKER
            //
            annotated = validateEmptyFiles(CHIPSEEKER_SIGNIFICANT(diffresults, txdb).annotated)
            bg_annotated = validateEmptyFiles(CHIPSEEKER_BACKGROUND(background, txdb).annotated)
        }

        // 
        // MODULE: Run GENEFORMATTER
        //
        geneformatter = GENEFORMATTER_SIGNIFICANT(annotated, annotation_index.collect())
        bg_geneformatter = GENEFORMATTER_BACKGROUND(bg_annotated, annotation_index.collect())
        corrected = validateEmptyFiles(geneformatter.corrected)
        complete = validateEmptyFiles(geneformatter.complete)
        bg_corrected = validateEmptyFiles(bg_geneformatter.corrected)
        bg_complete = validateEmptyFiles(bg_geneformatter.complete)
    
    } else {
        diffresults = channel.empty()
        background = channel.empty()
    }

    emit:
    stats = ch_multiqc_files            // channel: Analysis statistics for multiqc
    analysed = corrected                // channel: [meta, csv_files]
    complete = complete                 // channel: [meta, csv_files]
    bg_analysed = bg_corrected          // channel: [meta, csv_files]
    bg_complete = bg_complete           // channel: [meta, csv_files]

}
