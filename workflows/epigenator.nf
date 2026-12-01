/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/* 
 * Modules 
 */ 
include { FASTQC                                } from '../modules/nf-core/fastqc/main'
include { MULTIQC                               } from '../modules/nf-core/multiqc/main'
include { TRIMGALORE                            } from '../modules/nf-core/trimgalore/main'
include { ANNOTATION_INDEX                      } from '../modules/local/python/annotation_index'
include { SAMPLESHEET as SAMPLESHEET_PRIMARY    } from '../modules/local/linux/samplesheet_create'
include { SAMPLESHEET as SAMPLESHEET_ALL        } from '../modules/local/linux/samplesheet_create'
include { SAMPLESHEET as SAMPLESHEET_PRIMARY_BG } from '../modules/local/linux/samplesheet_create'
include { SAMPLESHEET as SAMPLESHEET_ALL_BG     } from '../modules/local/linux/samplesheet_create'
include { MERGE_FILES as MERGE_PRIMARY          } from '../modules/local/python/merge_files'
include { MERGE_FILES as MERGE_ALL              } from '../modules/local/python/merge_files'
include { MERGE_FILES as MERGE_PRIMARY_BG       } from '../modules/local/python/merge_files'
include { MERGE_FILES as MERGE_ALL_BG           } from '../modules/local/python/merge_files'

/* 
 * Plugins 
 */
include { paramsSummaryMap        } from 'plugin/nf-schema'

/* 
 * Subworkflows
 */
include { ANALYSE_DATA as PROTDNA } from '../subworkflows/local/analyse_data'
include { ANALYSE_DATA as RNASEQ  } from '../subworkflows/local/analyse_data'
include { ANALYSE_DATA as ATACSEQ } from '../subworkflows/local/analyse_data'

 /* 
 * Functions
 */
include { paramsSummaryMultiqc    } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML  } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText  } from '../subworkflows/local/utils_nfcore_epigenator_pipeline'
include { validateEmptyFiles      } from '../subworkflows/local/utils_nfcore_epigenator_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow EPIGENATOR {

    take:
    ch_samplesheet              // channel: samplesheet read in from --input
    bam_samplesheet             // channel: samplesheet read in from --bam_samplesheet
    counts_samplesheet          // channel: samplesheet read in from --count_samplesheet
    analysed_samplesheet        // channel: samplesheet read in from --analysed_samplesheet
    fasta                       // channel: reference genome read in from --fasta
    gtf                         // channel: annotation file read in from --gtf
    blacklist                   // channel: blacklist file read in from --blacklist_bed
    blacklist_provided          // boolean: whether a blacklist file was provided or not
    hisat_max_memory            // integer: maximum memory avalable for hisat2 to build index
    spike_in_fasta              // channel: spike-in reference genome read in from --spike_in_fasta
    spike_in_gtf                // channel: spike-in annotation read in from --spike_in_gtf
    spike_in_protdna            // boolean: whether to normalise Protein-DNA Interaction data using spike-in controls
    spike_in_rnaseq             // boolean: whether to normalise RNA-seq data using spike-in controls
    spike_in_atacseq             // boolean: whether to normalise ATAC-seq data using spike-in controls
    protdna_consensus_peaks     // channel: consensus peaks file read in from --protdna_consensus_peaks
    atacseq_consensus_peaks     // channel: consensus peaks file read in from --atacseq_consensus_peaks
    run_protdna                 // boolean: whether to perform Protein-DNA Interaction analysis
    run_rnaseq                  // boolean: whether to perform RNA-seq analysis
    run_atacseq                 // boolean: whether to perform ATAC-seq analysis
    protdna_controls            // boolean: whther controls were provided for Protein-DNA Interaction data to perform peak calling against
    atacseq_controls            // boolean: whther controls were provided for ATAC-seq data to perform peak calling against
    skip_fastqc                 // boolean: whether to perform fastqc
    skip_trimming               // boolean: whether to perform trimming 
    skip_alignment              // boolean: whether to skip read alignment or not
    skip_bamstats               // boolean: wether to skip bam stats calculations or not
    skip_protdna_peak_calling   // boolean: whether to skip peak calling for Protein-DNA Interaction data or not
    skip_atacseq_peak_calling   // boolean: whether to skip peak calling for ATAC-seq data or not
    skip_featurecounts          // boolean: whether to skip read quantification or not
    skip_pydeseq2               // boolean: whether to skip differential analysis or not
    skip_protdna_chipseeker     // boolean: whether to skip anotation using ChIPSeeker for Protein-DNA Interaction data or not
    skip_atacseq_chipseeker     // boolean: whether to skip anotation using ChIPSeeker for ATAC-seq data or not
    skip_merging                // boolean: whether to skip merghing of analysed data or not
    protdna_aligner             // string : which tool to use for alignment of Protein-DNA Interaction data
    rnaseq_aligner              // string : which tool to use for alignment of RNA-seq data
    atacseq_aligner             // string : which tool to use for alignment of ATAC-seq data
    protdna_peak_caller         // string : which tool to use for peak calling on Protein-DNA interaction data
    atacseq_peak_caller         // string : which tool to use for peak calling on ATAC-seq data
    effective_gsize             // string : effective genome size
    kmer_size                   // integer: size of kmers used to determine effective genome size
    mark_dups                   // boolean: whether to mark duplicates with Picard
    bigwigs                     // boolean: whether to create bigwig files
    deeptools_stats             // boolean: whether to generate deeptools statistics
    protdna_pydeseq2_norm       // string : normalisation method that should be used by pydeseq2 for Protein-DNA Interaction data
    rnaseq_pydeseq2_norm        // string : normalisation method that should be used by pydeseq2 for RNA-seq data
    atacseq_pydeseq2_norm       // string : normalisation method that should be used by pydeseq2 for ATAC-seq data
    seacr_threshold             // intger : the cut-off threshold for Seacr if no controls are provided to call peaks against
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    def ch_analysed_data = channel.empty()
    def ch_all = channel.empty()
    def ch_bg_analysed_data = channel.empty()
    def ch_bg_all = channel.empty()

    // 
    // MODULE: Run create_annotation_index
    // 
    annotation_index = validateEmptyFiles(ANNOTATION_INDEX(gtf).index)

    if (!skip_fastqc){
        //
        // MODULE: Run FastQC
        //
        FASTQC(ch_samplesheet)
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map{ _meta, file -> file })
    }

    if (!skip_trimming){
        // 
        // MODULE: RUN TRIMGALORE
        // 
        TRIMGALORE(ch_samplesheet)
        ch_multiqc_files = ch_multiqc_files.mix(TRIMGALORE.out.log.map{ _meta, file -> file })
        ch_multiqc_files = ch_multiqc_files.mix(TRIMGALORE.out.html.map{ _meta, file -> file })
        ch_multiqc_files = ch_multiqc_files.mix(TRIMGALORE.out.zip.map{ _meta, file -> file })
        
        // 
        // Validate whether TRIMGALORE output is empty
        // 
        trimgalore = validateEmptyFiles(TRIMGALORE.out.reads)
    } else {
        trimgalore = ch_samplesheet
    }
    
    //
    // Seperating data from different methods for analysis
    //
    seperate_methods = trimgalore.branch { meta, _file1 ->
        RNAseq: meta.method == "rnaseq"
        ATACseq: meta.method == "atacseq"
        ProtDNA: true
    }

    //
    // Seperating bam data from different methods for analysis
    //
    seperate_bams = bam_samplesheet.branch { meta, _bam ->
        RNAseq: meta.method == "rnaseq"
        ATACseq: meta.method == "atacseq"
        ProtDNA: true
    }

    //
    // Seperating quantification data from different methods for analysis
    //
    seperate_counts = counts_samplesheet.branch { meta, _counts ->
        RNAseq: meta.method == "rnaseq"
        ATACseq: meta.method == "atacseq"
        ProtDNA: true
    }

    if (run_protdna){
        // 
        // Subworkflow: Run PROTDNA
        // 
        protdna = PROTDNA(
            seperate_methods.ProtDNA,
            seperate_bams.ProtDNA,
            seperate_counts.ProtDNA,
            fasta,
            gtf,
            annotation_index,
            blacklist,
            blacklist_provided,
            spike_in_protdna,
            spike_in_fasta,
            spike_in_gtf,
            protdna_consensus_peaks,
            hisat_max_memory,
            protdna_aligner,
            protdna_controls,
            protdna_peak_caller,
            effective_gsize,
            kmer_size,
            seacr_threshold,
            mark_dups,
            bigwigs,
            deeptools_stats,
            protdna_pydeseq2_norm,
            skip_alignment,
            skip_bamstats,
            skip_protdna_peak_calling,
            skip_featurecounts,
            skip_pydeseq2,
            skip_protdna_chipseeker
        )

        ch_multiqc_files = ch_multiqc_files.mix(protdna.stats)
        ch_analysed_data = ch_analysed_data.mix(validateEmptyFiles(protdna.analysed))
        ch_all = ch_all.mix(validateEmptyFiles(protdna.complete))
        ch_bg_analysed_data = ch_bg_analysed_data.mix(validateEmptyFiles(protdna.bg_analysed))
        ch_bg_all = ch_bg_all.mix(validateEmptyFiles(protdna.bg_complete))
    }

    if (run_rnaseq){
        // 
        // Subworkflow: Run PROTDNA
        // 
        rnaseq = RNASEQ(
            seperate_methods.RNAseq,
            seperate_bams.RNAseq,
            seperate_counts.RNAseq,
            fasta,
            gtf,
            annotation_index,
            channel.empty(),
            false,
            spike_in_rnaseq,
            spike_in_fasta,
            spike_in_gtf,
            gtf,
            hisat_max_memory,
            rnaseq_aligner,
            false,
            [],
            [],
            [],
            1,
            mark_dups,
            bigwigs,
            false,
            rnaseq_pydeseq2_norm,
            skip_alignment,
            skip_bamstats,
            true,
            skip_featurecounts,
            skip_pydeseq2,
            true
        )

        ch_multiqc_files = ch_multiqc_files.mix(rnaseq.stats)
        ch_analysed_data = ch_analysed_data.mix(validateEmptyFiles(rnaseq.analysed))
        ch_all = ch_all.mix(validateEmptyFiles(rnaseq.complete))
        ch_bg_analysed_data = ch_bg_analysed_data.mix(validateEmptyFiles(rnaseq.bg_analysed))
        ch_bg_all = ch_bg_all.mix(validateEmptyFiles(rnaseq.bg_complete))
    }

    if (run_atacseq){
        // 
        // Subworkflow: Run ATACSEQ
        // 
        atacseq = ATACSEQ(
            seperate_methods.ATACseq,
            seperate_bams.ATACseq,
            seperate_counts.ATACseq,
            fasta,
            gtf,
            annotation_index,
            blacklist,
            blacklist_provided,
            spike_in_atacseq,
            spike_in_fasta,
            spike_in_gtf,
            atacseq_consensus_peaks,
            hisat_max_memory,
            atacseq_aligner,
            atacseq_controls,
            atacseq_peak_caller,
            effective_gsize,
            kmer_size,
            seacr_threshold,
            mark_dups,
            bigwigs,
            deeptools_stats,
            atacseq_pydeseq2_norm,
            skip_alignment,
            skip_bamstats,
            skip_atacseq_peak_calling,
            skip_featurecounts,
            skip_pydeseq2,
            skip_atacseq_chipseeker
        )

        ch_multiqc_files = ch_multiqc_files.mix(atacseq.stats)
        ch_analysed_data = ch_analysed_data.mix(validateEmptyFiles(atacseq.analysed))
        ch_all = ch_all.mix(validateEmptyFiles(atacseq.complete))
        ch_bg_analysed_data = ch_bg_analysed_data.mix(validateEmptyFiles(atacseq.bg_analysed))
        ch_bg_all = ch_bg_all.mix(validateEmptyFiles(atacseq.bg_complete))
    }

    ch_analysed_data = ch_analysed_data.mix(analysed_samplesheet)

    if (!skip_merging){
        grouped = ch_analysed_data
            .map{meta, tsv -> ["${meta.comparison}_primary", [meta.target, tsv]]}
            .groupTuple()
            .map{comparison, tsvs -> [[id:comparison, included: 'primary', content: 'significant', empty: false], tsvs]}

        grouped_files = ch_analysed_data
            .map{meta, tsv -> [[id: "${meta.comparison}_primary", included: 'primary', content: meta.content, empty: false], tsv]}

        tsv_samplesheets_primary = validateEmptyFiles(SAMPLESHEET_PRIMARY(grouped, "id,file").samplesheet).join(grouped_files)

        validateEmptyFiles(MERGE_PRIMARY(tsv_samplesheets_primary).merged)

        grouped_all = ch_all
            .map{meta, tsv -> ["${meta.comparison}_all", [meta.target, tsv]]}
            .groupTuple()
            .map{comparison, tsvs -> [[id:comparison, included: 'all', content: 'significant', empty: false], tsvs]}

        grouped_all_files = ch_all
            .map{meta, tsv -> [[id: "${meta.comparison}_all", included: 'all', content: meta.content, empty: false], tsv]}

        tsv_samplesheets_all = validateEmptyFiles(SAMPLESHEET_ALL(grouped_all, "id,file").samplesheet).join(grouped_all_files)

        validateEmptyFiles(MERGE_ALL(tsv_samplesheets_all).merged)


        grouped_bg = ch_bg_analysed_data
            .map{meta, tsv -> ["${meta.comparison}_primary_bg", [meta.target, tsv]]}
            .groupTuple()
            .map{comparison, tsvs -> [[id:comparison, included: 'primary', content: 'background', empty: false], tsvs]}

        grouped_files_bg = ch_bg_analysed_data
            .map{meta, tsv -> [[id: "${meta.comparison}_primary_bg", included: 'primary', content: meta.content, empty: false], tsv]}

        tsv_samplesheets_primary_bg = validateEmptyFiles(SAMPLESHEET_PRIMARY_BG(grouped_bg, "id,file").samplesheet).join(grouped_files_bg)

        validateEmptyFiles(MERGE_PRIMARY_BG(tsv_samplesheets_primary_bg).merged)

        grouped_all_bg = ch_bg_all
            .map{meta, tsv -> ["${meta.comparison}_all_bg", [meta.target, tsv]]}
            .groupTuple()
            .map{comparison, tsvs -> [[id:comparison, included: 'all', content: 'background', empty: false], tsvs]}

        grouped_all_files_bg = ch_bg_all
            .map{meta, tsv -> [[id: "${meta.comparison}_all_bg", included: 'all', content: meta.content, empty: false], tsv]}

        tsv_samplesheets_all_bg = validateEmptyFiles(SAMPLESHEET_ALL_BG(grouped_all_bg, "id,file").samplesheet).join(grouped_all_files_bg)

        validateEmptyFiles(MERGE_ALL_BG(tsv_samplesheets_all_bg).merged)
    }
    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'epigenator_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'epigenator'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList()  // channel: /path/to/multiqc_report.html
    versions       = ch_versions                                                    // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
