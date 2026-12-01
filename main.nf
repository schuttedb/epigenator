#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    EpiGenator
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/schuttedb/epigenator
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/* 
 * Workflows
 */
include { EPIGENATOR                               } from './workflows/epigenator'

/* 
 * Subworkflows 
 */
include { PIPELINE_INITIALISATION                  } from './subworkflows/local/utils_nfcore_epigenator_pipeline'
include { PIPELINE_COMPLETION                      } from './subworkflows/local/utils_nfcore_epigenator_pipeline'

/* 
 * Functions
 */
include { getGenomeAttribute                       } from './subworkflows/local/utils_nfcore_epigenator_pipeline'
include { getSpikeInAttribute                      } from './subworkflows/local/utils_nfcore_epigenator_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    GENOME PARAMETER VALUES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

params.fasta            = getGenomeAttribute('fasta')
params.gtf              = getGenomeAttribute('gtf')
params.effective_gsize  = getGenomeAttribute('macs_gsize')
params.spike_in_fasta   = getSpikeInAttribute('fasta')
params.spike_in_gtf     = getSpikeInAttribute('gtf')

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_EPIGENATOR {

    take:
    samplesheet                 // channel: samplesheet read in from --input
    bam_samplesheet             // channel: samplesheet read in from --bam_samplesheet
    counts_samplesheet          // channel: samplesheet read in from --count_samplesheet
    analysed_samplesheet        // channel: samplesheet read in from --analysed_samplesheet
    fasta                       // channel: reference genome read in from --fasta
    gtf                         // channel: annotation file read in from --gtf
    blacklist                   // channel: blacklist file read in from --blacklist_bed
    spike_in_fasta              // channel: spike-in reference genome read in from --spike_in_fasta
    spike_in_gtf                // channel: spike-in annotation read in from --spike_in_gtf
    protdna_consensus_peaks     // channel: consensus peaks file read in from --protdna_consensus_peaks
    atacseq_consensus_peaks     // channel: consensus peaks file read in from --ataqseq_consensus_peaks
    hisat_max_memory            // integer: maximum memory avalable for hisat2 to build the index
    blacklist_provided          // boolean: whether a blacklist file was provided or not
    spike_in_protdna            // boolean: whether to normalise Protein-DNA Interaction data using spike-in controls
    spike_in_rnaseq             // boolean: whether to normalise RNA-seq data using spike-in controls
    spike_in_atacseq            // boolean: whether to normalise ATAC-seq data using spike-in controls
    run_protdna                 // boolean: whether to run the Protein-DNA Interaction analysis pipeline or not
    run_rnaseq                  // boolean: whether to run the RNA-seq analysis pipeline or not
    run_atacseq                 // boolean: whether to run the ATAC-seq analysis pipeline or not
    protdna_controls            // boolean: whether controls were provided for Protein-DNA Interaction data to perform peak calling against
    atacseq_controls            // boolean: whether controls were provided for ATAC-seq data to perform peak calling against
    skip_protdna_peak_calling   // boolean: whether to skip peak calling for Protein-DNA Interaction data or not
    skip_atacseq_peak_calling   // boolean: whether to skip peak calling for ATAC-seq data or not
    skip_fastqc                 // boolean: whether to skip fastqc or not
    skip_trimming               // boolean: whether to skip trimming or not
    skip_alignment              // boolean: whether to skip read alignment or not
    skip_bamstats               // boolean: whether to skip bam stats calculations or not
    skip_featurecounts          // boolean: whether to skip data quantification or not
    skip_pydeseq2               // boolean: whether to skip PyDeSeq2 analysis or not
    skip_protdna_chipseeker     // boolean: whether to skip annotation with ChIPSeeker for Protein-DNA Interaction data or not
    skip_atacseq_chipseeker     // boolean: whether to skip annotation with ChIPSeeker for ATAC-seq data or not
    skip_merging                // boolean: whether to skip merging of analysed data or not

    main:

    //
    // WORKFLOW: Run pipeline
    //
    EPIGENATOR (
        samplesheet,
        bam_samplesheet,
        counts_samplesheet,
        analysed_samplesheet,
        fasta,
        gtf,
        blacklist,
        blacklist_provided,
        hisat_max_memory,
        spike_in_fasta,
        spike_in_gtf,
        spike_in_protdna,
        spike_in_rnaseq,
        spike_in_atacseq,
        protdna_consensus_peaks,
        atacseq_consensus_peaks,
        run_protdna,
        run_rnaseq,
        run_atacseq,
        protdna_controls,
        atacseq_controls,
        skip_fastqc,
        skip_trimming,
        skip_alignment,
        skip_bamstats,
        skip_protdna_peak_calling,
        skip_atacseq_peak_calling,
        skip_featurecounts,
        skip_pydeseq2,
        skip_protdna_chipseeker,
        skip_atacseq_chipseeker,
        skip_merging,
        params.protdna_aligner,
        params.rnaseq_aligner,
        params.atacseq_aligner,
        params.protdna_peakcaller,
        params.atacseq_peakcaller,
        params.effective_gsize,
        params.kmer_size,
        params.mark_dups,
        params.bigwigs,
        params.deeptools_stats,
        params.protdna_pydeseq2_norm,
        params.rnaseq_pydeseq2_norm,
        params.atacseq_pydeseq2_norm,
        params.seacr_threshold,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir
    )
    emit:
    multiqc_report = EPIGENATOR.out.multiqc_report // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:

    if (params.maximum_memory){
        hisat_max_memory = params.maximum_memory - 2
    } else {
        hisat_max_memory = 70
    }

    genome_readme = params.genomes[ params.genome ]?.readme
    if (genome_readme && file(genome_readme).exists()) {
        file("${params.outdir}/genome/").mkdirs()
        file(genome_readme).copyTo("${params.outdir}/genome/")
    }

    spike_in_readme = params.genomes[ params.spike_in_genome ]?.readme
    if (spike_in_readme && file(spike_in_readme).exists()) {
        file("${params.outdir}/spike_in/").mkdirs()
        file(genome_readme).copyTo("${params.outdir}/spike_in/")
    }
    
    protdna_spike_in = params.spike_in_protdna
    rnaseq_spike_in = params.spike_in_rnaseq
    atacseq_spike_in = params.spike_in_atacseq

    fasta_required = true
    gtf_required = true

    skip_alignment = false
    skip_bamstats = false
    skip_featurecounts = false
    skip_pydeseq2 = false
    skip_protdna_chipseeker = false
    skip_atacseq_chipseeker = false
    skip_merging = false
    data_provided = true

    if (params.spike_in_all){
    protdna_spike_in = true
    rnaseq_spike_in = true
    atacseq_spike_in = true
    }

    if (params.blacklist){
        blacklist_provided = true
    } else {
        blacklist_provided = false
    }

    run_protdna = params.run_protdna
    run_rnaseq = params.run_rnaseq
    run_atacseq = params.run_atacseq
    skip_fastqc = params.skip_fastqc
    skip_trimming = params.skip_trimming
    skip_protdna_chipseeker = params.skip_chipseeker
    skip_atacseq_chipseeker = params.skip_chipseeker

    if (!params.input){
        run_protdna = false
        run_rnaseq = false
        run_atacseq = false
        skip_fastqc = true
        skip_trimming = true
        skip_merging = true
        data_provided = false
        protdna_controls = false
        atacseq_controls = false
    } else {
        protdna_controls = params.protdna_controls_included
        atacseq_controls = params.atacseq_controls_included
    }

    if (params.bam_samplesheet){
        run_protdna = true
        run_rnaseq = true
        run_atacseq = true
        skip_fastqc = true
        skip_trimming = true
        skip_alignment = true
        skip_bamstats = false
        skip_protdna_peak_calling = false
        skip_featurecounts = false
        skip_pydeseq2 = false
        skip_merging = false
        data_provided = true
        protdna_controls = params.protdna_controls_included
        atacseq_controls = params.atacseq_controls_included
    }

    if (params.protdna_consensus_peaks){
        skip_protdna_peak_calling = true
        skip_protdna_chipseeker = true
    } else {
        skip_protdna_peak_calling = false
    }

    if (params.atacseq_consensus_peaks){
        skip_atacseq_peak_calling = true
        skip_atacseq_chipseeker = true
    } else {
        skip_atacseq_peak_calling = false
    }

    if (params.count_samplesheet){
        fasta_required = false
        run_protdna = true
        run_rnaseq = true
        run_atacseq = true
        skip_fastqc = true
        skip_trimming = true
        skip_alignment = true
        skip_bamstats = true
        skip_protdna_peak_calling = true
        skip_atacseq_peak_calling = true
        skip_featurecounts = true
        skip_pydeseq2 = false
        skip_merging = false
        data_provided = true
    }

    if (params.analysed_samplesheet){
        fasta_required = false
        gtf_required = false
        run_protdna = false
        run_rnaseq = false
        run_atacseq = false
        skip_fastqc = true
        skip_trimming = true
        skip_merging = false
        data_provided = true
    }

    if (!data_provided){
        error("Please provided input data using --input.")
    }

    if (params.exit_after_fastqc){
        skip_fastqc = false
        skip_trimming = true
        run_protdna = false
        run_rnaseq = false
        skip_merging = true
    }

    if (params.exit_after_trimming){
        skip_trimming = false
        run_protdna = false
        run_rnaseq = false
        run_atacseq = false
        skip_merging = true
    }

    if (params.exit_after_alignment){
        skip_alignment = false
        skip_bamstats = true
        skip_protdna_peak_calling = true
        skip_atacseq_peak_calling = true
        skip_featurecounts = true
        skip_pydeseq2 = true
        skip_protdna_chipseeker = true
        skip_atacseq_chipseeker = true
        skip_merging = true
    }

    if (params.exit_after_bamstats){
        skip_bamstats = false
        skip_protdna_peak_calling = true
        skip_atacseq_peak_calling = true
        skip_featurecounts = true
        skip_pydeseq2 = true
        skip_protdna_chipseeker = true
        skip_atacseq_chipseeker = true
        skip_merging = true
    }

    if (params.exit_after_peakcalling){
        skip_protdna_peak_calling = false
        skip_atacseq_peak_calling = false
        skip_featurecounts = true
        skip_pydeseq2 = true
        skip_protdna_chipseeker = true
        skip_atacseq_chipseeker = true
        skip_merging = true
    }

    if (params.exit_after_quantification){
        skip_featurecounts = false
        skip_pydeseq2 = true
        skip_protdna_chipseeker = true
        skip_merging = true
    }

    if (params.exit_after_pydeseq2){
        skip_pydeseq2 = false
        skip_merging = true
    }

    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.bam_samplesheet,
        params.count_samplesheet,
        params.analysed_samplesheet,
        params.help,
        params.help_full,
        params.show_hidden,
        params.fasta,
        fasta_required,
        params.gtf,
        gtf_required,
        params.blacklist,
        params.spike_in_fasta,
        params.spike_in_gtf,
        protdna_spike_in,
        rnaseq_spike_in,
        atacseq_spike_in,
        params.protdna_consensus_peaks,
        params.atacseq_consensus_peaks
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_EPIGENATOR (
        PIPELINE_INITIALISATION.out.samplesheet,
        PIPELINE_INITIALISATION.out.bam_samplesheet,
        PIPELINE_INITIALISATION.out.counts_samplesheet,
        PIPELINE_INITIALISATION.out.analysed_samplesheet,
        PIPELINE_INITIALISATION.out.fasta,
        PIPELINE_INITIALISATION.out.gtf,
        PIPELINE_INITIALISATION.out.blacklist,
        PIPELINE_INITIALISATION.out.spike_in_fasta,
        PIPELINE_INITIALISATION.out.spike_in_gtf,
        PIPELINE_INITIALISATION.out.protdna_consensus_peaks,
        PIPELINE_INITIALISATION.out.atacseq_consensus_peaks,
        hisat_max_memory,
        blacklist_provided,
        protdna_spike_in,
        rnaseq_spike_in,
        atacseq_spike_in,
        run_protdna,
        run_rnaseq,
        run_atacseq,
        protdna_controls,
        atacseq_controls,
        skip_protdna_peak_calling,
        skip_atacseq_peak_calling,
        skip_fastqc,
        skip_trimming,
        skip_alignment,
        skip_bamstats,
        skip_featurecounts,
        skip_pydeseq2,
        skip_protdna_chipseeker,
        skip_atacseq_chipseeker,
        skip_merging
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_EPIGENATOR.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
