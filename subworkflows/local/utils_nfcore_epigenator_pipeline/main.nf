//
// Subworkflow with functionality specific to the EpiGenator pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/* 
 * Subworkflows 
 */
include { UTILS_NFSCHEMA_PLUGIN                                  } from '../../nf-core/utils_nfschema_plugin'

/* 
 * Plugins  
 */
include { paramsSummaryMap                                       } from 'plugin/nf-schema'
include { samplesheetToList                                      } from 'plugin/nf-schema'
include { paramsHelp                                             } from 'plugin/nf-schema'

/* 
 * Functions 
 */
include { completionEmail                                        } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary                                      } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE                                  } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE                                } from '../../nf-core/utils_nextflow_pipeline'

/* 
 * Modules 
 */
include { VALIDATE_CONDITION_AND_REPLICATE_NUMBER as VCRN_FASTQ  } from '../../../modules/local/python/validate_condition_and_replicate_number'
include { VALIDATE_CONDITION_AND_REPLICATE_NUMBER as VCRN_BAM    } from '../../../modules/local/python/validate_condition_and_replicate_number'
include { VALIDATE_CONDITION_AND_REPLICATE_NUMBER as VCRN_COUNTS } from '../../../modules/local/python/validate_condition_and_replicate_number'
include { GUNZIP as GUNZIP_FASTA                                 } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_GTF                                   } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_BLACKLIST_BED                         } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_SPIKE_IN_FASTA                        } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_SPIKE_IN_GTF                          } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_CONSENSUS                             } from '../../../modules/nf-core/gunzip/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version                 // boolean: Display version and exit
    validate_params         // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs         // boolean: Do not use coloured log outputs
    nextflow_cli_args       // array  : List of positional nextflow CLI args
    outdir                  // string : The output directory where the results will be saved
    input                   // string : Path to input samplesheet
    bam_samplesheet         // string : Path to bam samplesheet
    count_samplesheet       // string : Path to counts samplesheet
    analysed_samplesheet    // string : Path to analysed samplesheet
    help                    // boolean: Display help message and exit
    help_full               // boolean: Show the full help message
    show_hidden             // boolean: Show hidden parameters in the help message
    fasta                   // string : Path to FASTA file
    fasta_required          // boolean: Throw error if FASTA file not provided
    gtf                     // string : Path to GTF file
    gtf_required            // boolean: Throw error if GTF file not provided
    blacklist               // string : Path to blacklist BED file
    spike_in_fasta          // string : Path to spike-in FASTA file
    spike_in_gtf            // string : Path to spike-in GTF file
    spike_in_protdna        // boolean: Whether to normalise Protein-DNA Interaction data using spike-in controls
    spike_in_rnaseq         // boolean: Whether to normalise RNA-seq data using spike-in controls
    spike_in_atacseq        // boolean: Whether to normalise ATAC-seq data using spike-in controls
    protdna_consensus_peaks // string : Path to existing file with Protein-DNA Interaction peak locations
    atacseq_consensus_peaks // string : Path to existing file with ATAC-seq peak locations

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    // 
    // Unzip any gzipped genome files
    //
    if (fasta) {
        fasta_ch = channel.fromPath(fasta)
        fasta_ch = fasta_ch.map{fasta_file -> [[id: fasta_file.simpleName], validateGenomeFiles(fasta_file, "FASTA")]}
        fasta = file(fasta)

        if (fasta.extension == "gz") {
            fasta_ch = GUNZIP_FASTA(fasta_ch).gunzip
            fasta_ch = validateEmptyFiles(fasta_ch)
        }
    } else if(!fasta_required){
        fasta_ch = channel.empty()
    } else {
        error("Please provide a FASTA file using the --fasta parameter")
    }
    
    if (gtf) {
        gtf_ch = channel.fromPath(gtf)
        gtf_ch = gtf_ch.map{gtf_file -> [[id: gtf_file.simpleName], validateGenomeFiles(gtf_file, "GTF")]}
        gtf = file(gtf)

        if (gtf.extension == "gz") {
            gtf_ch = GUNZIP_GTF(gtf_ch).gunzip
            gtf_ch = validateEmptyFiles(gtf_ch)
        }
    }else if(!gtf_required){
        gtf_ch = channel.empty()
    } else {
        error("Please provide a GTF file using the --gtf parameter")
    }


    if (blacklist) {
        blacklist_ch = channel.fromPath(blacklist)
        blacklist_ch = blacklist_ch.map{blacklist_file -> [[id: blacklist_file.simpleName], validateGenomeFiles(blacklist_file, "Blacklist")]}
        blacklist = file(blacklist)

        if (blacklist.extension == "gz") {
            blacklist_ch = GUNZIP_BLACKLIST_BED(blacklist_ch).gunzip
            blacklist_ch = validateEmptyFiles(blacklist_ch)
        }

    } else {
        blacklist_ch = channel.empty()
    }

    if (spike_in_protdna || spike_in_rnaseq || spike_in_atacseq) {
        if (spike_in_fasta) {
            spike_in_fasta_ch = channel.fromPath(spike_in_fasta)
            spike_in_fasta_ch = spike_in_fasta_ch.map{spike_in_file -> [[id: spike_in_file.simpleName], validateGenomeFiles(spike_in_file, "Spike-in FASTA")]}
            spike_in_fasta = file(spike_in_fasta)

            if (spike_in_fasta.extension == "gz") {
                spike_in_fasta_ch = GUNZIP_SPIKE_IN_FASTA(spike_in_fasta_ch).gunzip
                spike_in_fasta_ch = validateEmptyFiles(spike_in_fasta_ch)
            }
        } else if(!fasta_required){
            spike_in_fasta_ch = channel.empty()
        } else {
            error("Please provide a spike-in FASTA file using the --spike_in_fasta parameter")
        }
    } else {
        spike_in_fasta_ch = channel.empty()
    }

    if (spike_in_rnaseq){
        if (spike_in_gtf) {
                spike_in_gtf_ch = channel.fromPath(spike_in_gtf)
                spike_in_gtf_ch = spike_in_gtf_ch.map{spike_in_file -> [[id: spike_in_file.simpleName], validateGenomeFiles(spike_in_file, "Spike-in GTF")]}
                spike_in_gtf = file(spike_in_gtf)

                if (spike_in_gtf.extension == "gz") {
                    spike_in_gtf_ch = GUNZIP_SPIKE_IN_GTF(spike_in_gtf_ch).gunzip
                    spike_in_gtf_ch = validateEmptyFiles(spike_in_gtf_ch)
                }
            } else if (!gtf_required){
                spike_in_gtf = channel.empty()
            } else {
                error("Please provide a spike-in GTF file using the --spike_in_gtf parameter")
            }
    } else {
        spike_in_gtf_ch = channel.empty()
    }

    if (protdna_consensus_peaks) {
        protdna_consensus_ch = channel.fromPath(protdna_consensus_peaks)
        protdna_consensus_ch = protdna_consensus_ch.map{consensus_file -> [[id: consensus_file.simpleName], validateGenomeFiles(consensus_file, "Consensus Protein-DNA Peaks")]}
        protdna_consensus_peaks = file(protdna_consensus_peaks)

        if (protdna_consensus_peaks.extension == "gz") {
            protdna_consensus_ch = GUNZIP_CONSENSUS(protdna_consensus_ch).gunzip
            protdna_consensus_ch = validateEmptyFiles(protdna_consensus_ch)
        }
    } else {
        protdna_consensus_ch = channel.empty()
    }

    if (atacseq_consensus_peaks) {
        atacseq_consensus_ch = channel.fromPath(atacseq_consensus_peaks)
        atacseq_consensus_ch = atacseq_consensus_ch.map{consensus_file -> [[id: consensus_file.simpleName], validateGenomeFiles(consensus_file, "Consensus ATAC-seq Peaks")]}
        atacseq_consensus_peaks = file(atacseq_consensus_peaks)

        if (atacseq_consensus_peaks.extension == "gz") {
            atacseq_consensus_ch = GUNZIP_CONSENSUS(atacseq_consensus_ch).gunzip
            atacseq_consensus_ch = validateEmptyFiles(atacseq_consensus_ch)
        }
    } else {
        atacseq_consensus_ch = channel.empty()
    }

    if (input){
        //
        // Validate number of conditions and replicates
        //
        samplesheet_error = VCRN_FASTQ(file(input))
        samplesheet_error.log.splitCsv().collect().subscribe { row ->
        
            def clean_row_text = row.join("\n ")

            error "\n" +
                "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
                " FASTQ SAMPLESHEET ERROR:\n" +
                " ${clean_row_text}\n" +
                "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        }


        //
        // Create channel from input file provided through params.input
        //
        channel
            .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
            .map {
                meta, fastq_1, fastq_2 ->
                    if (!fastq_2) {
                        return [ meta.id, meta + [ single_end:true ], [ fastq_1 ] ]
                    } else {
                        return [ meta.id, meta + [ single_end:false ], [ fastq_1, fastq_2 ] ]
                    }
            }
            .groupTuple()
            .map { samplesheet ->
                validateInputSamplesheet(samplesheet)
            }
            .map {
                meta, fastqs ->
                    return [ meta, fastqs.flatten() ]
            }
            .map { meta, fastqs ->
                [
                    [
                        id: meta.id?.toLowerCase(),
                        method: meta.method?.toLowerCase(),
                        target: meta.target?.toLowerCase(),
                        condition: meta.condition?.toLowerCase(),
                        group: meta.group? meta.group?.toLowerCase(): false,
                        replicate: meta.replicate,
                        single_end: meta.single_end,
                        empty: false
                    ], fastqs
                ]
            }
            .set { ch_samplesheet }

        ch_samplesheet = validateEmptyFiles(ch_samplesheet)
    } else {
        ch_samplesheet = channel.empty()
    }

    if (bam_samplesheet){
        //
        // Validate number of conditions and replicates
        //
        samplesheet_error = VCRN_BAM(file(bam_samplesheet))
        samplesheet_error.log.splitCsv().collect().subscribe { row ->
        
            def clean_row_text = row.join("\n ")

            error "\n" +
                "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
                " BAM SAMPLESHEET ERROR:\n" +
                " ${clean_row_text}\n" +
                "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        }


        //
        // Create channel from bam samplesheet provided through params.bam_samplesheet
        //
        channel
            .fromList(samplesheetToList(bam_samplesheet, "${projectDir}/assets/bam_schema.json"))
            .map {
                meta, reference_bam, spike_in_bam ->
                    if (!spike_in_bam) {
                        return [ meta.id, meta + [ spike_in:false ], [ reference_bam ] ]
                    } else {
                        return [ meta.id, meta + [ spike_in:true ], [ reference_bam, spike_in_bam ] ]
                    }
            }
            .groupTuple()
            .map { samplesheet ->
                validateInputSamplesheet(samplesheet)
            }
            .map {
                meta, fastqs ->
                    return [ meta, fastqs.flatten() ]
            }
            .map { meta, bams ->
                [
                    [
                        id: meta.id?.toLowerCase(),
                        method: meta.method?.toLowerCase(),
                        target: meta.target?.toLowerCase(),
                        condition: meta.condition?.toLowerCase(),
                        group: meta.group? meta.group?.toLowerCase(): false,
                        replicate: meta.replicate,
                        single_end: meta.single_end,
                        spike_in: meta.spike_in,
                        empty: false
                    ], bams
                ]
            }
            .set { ch_bam_samplesheet }

        validateEmptyFiles(ch_bam_samplesheet)
    } else {
        ch_bam_samplesheet = channel.empty()
    }

    if (count_samplesheet){
        //
        // Validate number of conditions and replicates
        //
        samplesheet_error = VCRN_COUNTS(file(count_samplesheet))
        samplesheet_error.log.splitCsv().collect().subscribe { row ->
        
            def clean_row_text = row.join("\n ")

            error "\n" +
                "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
                " COUNTS SAMPLESHEET ERROR:\n" +
                " ${clean_row_text}\n" +
                "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        }


        //
        // Create channel from counts samplesheet provided through params.count_samplesheet
        //
        channel
            .fromList(samplesheetToList(count_samplesheet, "${projectDir}/assets/count_schema.json"))
            .map { meta, files ->
                [
                    [
                        id: meta.id?.toLowerCase(),
                        method: meta.method?.toLowerCase(),
                        target: meta.target?.toLowerCase(),
                        condition: meta.condition?.toLowerCase(),
                        group: meta.group? meta.group?.toLowerCase(): false,
                        replicate: meta.replicate,
                        counts: meta.counts,
                        spike_in_counts: meta.spike_in_counts,
                        empty: false
                    ], files
                ]
            }
            .set { ch_counts_samplesheet }

        validateEmptyFiles(ch_counts_samplesheet)
    } else {
        ch_counts_samplesheet = channel.empty()
    }

    if (analysed_samplesheet){

        //
        // Create channel from analysed samplesheet provided through params.analysed_samplesheet
        //
        channel
            .fromList(samplesheetToList(analysed_samplesheet, "${projectDir}/assets/analysed_schema.json"))
            .map { meta, files ->
                [
                    [
                        id: meta.id?.toLowerCase(),
                        target: meta.target?.toLowerCase(),
                        comparison: meta.comparison?.toLowerCase(),
                        empty: false
                    ], files
                ]
            }
            .set { ch_analysed_samplesheet }

        validateEmptyFiles(ch_analysed_samplesheet)
    } else {
        ch_analysed_samplesheet = channel.empty()
    }

    emit:
    samplesheet             = ch_samplesheet            // channel: [meta, [data files]]
    bam_samplesheet         = ch_bam_samplesheet        // channel: [meta, [bam files]]
    counts_samplesheet      = ch_counts_samplesheet     // channel: [meta, count files]
    analysed_samplesheet    = ch_analysed_samplesheet   // channel: [meta, analysed files]
    versions                = ch_versions
    fasta                   = fasta_ch                  // channel: [meta, fasta file]
    gtf                     = gtf_ch                    // channel: [meta, annotation file]
    blacklist               = blacklist_ch              // channel: [meta, blacklist file]
    spike_in_fasta          = spike_in_fasta_ch         // channel: [meta, spike-in fasta file]
    spike_in_gtf            = spike_in_gtf_ch           // channel: [meta, spike-in gtf file]
    protdna_consensus_peaks = protdna_consensus_ch      // channel: [meta, consensus peak file]
    atacseq_consensus_peaks = atacseq_consensus_ch      // channel: [meta, consensus peak file]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()
}

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]
    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    return [ metas[0], fastqs ]
}

//
// Get attribute from genome config file e.g. fasta
//
def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[ params.genome ].containsKey(attribute)) {
            return params.genomes[ params.genome ][ attribute ]
        }
    }
    return null
}

//
// Get attribute from genome config file e.g. fasta
//
def getSpikeInAttribute(attribute) {
    if (params.genomes && params.spike_in_genome && params.genomes.containsKey(params.spike_in_genome)) {
        if (params.genomes[ params.spike_in_genome ].containsKey(attribute)) {
            return params.genomes[ params.spike_in_genome ][ attribute ]
        }
    }
    return null
}

//
// Validate whether genome files exist and are not empty
//
def validateGenomeFiles(file_path, file_name) {
    if (file_path.exists()) {
        if (file_path.empty()){
            error("${file_name} file is empty: ${file_path}")
            
        } else {
            return file_path
        }
    } else {
        error("${file_name} file not found: ${file_path}")
    }
}

// 
// Validate whether specific files are empty or not
// 
def checkEmpty(meta, files){
    if (files instanceof List){
        files.each{file ->
            if (file.empty()){
                meta.empty = true
            }
        }
    }
    else {
        if (files.empty()){
            meta.empty = true
        }
    }
    return [meta, files]
}

// 
// Filter out any empty files
// 
def filterOutEmpty(ch){
    def filter_empty = ch.branch{ meta, _files ->
        Empty: meta.empty == true
        Not_empty: true
    }
    return filter_empty
}

// 
// Show empty files
// 
def printEmpty(empty_ch){
    empty_ch
        .map{meta, files -> "File(s): ${files}; Meta data: ${meta}"}
        .collect()
        .subscribe { row ->
        def clean_row_text = row.join("\n\n ")

        error "\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
            " These files are empty:\n\n" +
            " ${clean_row_text}\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    }
}

// 
// Validate whether files in channel are empty and throw a error if files are found
// 
def validateEmptyFiles(ch){
    def checked = ch.map{meta, files -> checkEmpty(meta, files)}
    def filtered = filterOutEmpty(checked)
    def empty_ch = filtered.Empty
    printEmpty(empty_ch)
    return filtered.Not_empty
}


//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
            "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
            "  Currently, the available genome keys are:\n" +
            "  ${params.genomes.keySet().join(", ")}\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "GenomeInfoDb (Arora et al. 2026),",
            "Picard (Broad Institut 2019),",
            "Samtools (Danecek et al. 2021),",
            "Star (Dobin et al. 2013),",
            "MACS3 (Doherty et al. 2016),",
            "MultiQC (Ewels et al. 2016),",
            "Matplotlib (hunter 2007),",
            "Bowtie2 (Langmead and Salzberg 2012),",
            "GenomicFeatures (Lawrence et al. 2013),",
            "GenomicRanges (Lawrence et al. 2013),",
            "BWA Mem3 (Li 2013),",
            "FeatureCounts (Liao et al. 2014),",
            "HISAT2 (Kim et al. 2019),",
            "Trim Galore (Krueger)",
            "SEACR (Meers et al. 2019),",
            "txdbmaker (Pagès et al. 2026),",
            "Scikit-learn (Pedregosa et al. 2011),",
            "BEDTools (Quinlan and Hall 2010),",
            "deepTools2 (Ramírez et al. 2016),",
            "PyRanges1 (Stovner et al. 2025),",
            "ChIPseeker (Wang et al. 2022),",
            "Seaborn (waskom 2021) and",
            "Khmer (Zhang et al. 2014)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Arora, S., Morgan, M., Carlson, M., Pagès, H. (2026). GenomeInfoDb: Utilities for manipulating chromosome names, including modifying them to follow a particular naming style. doi:10.18129/B9.bioc.GenomeInfoDb. R package version 1.48.0</li>",
            "<li>Broad Institute, GitHub Repository. (2019). Picard Toolkit.</li/>",
            "<li>Danecek, P., Bonfield, J., Liddle, J., Marshall J., Ohan, V., Pollard, M., Whitwham, A., Keane, T., McCarthy, S., Davies, R., Li, H., (2021). Twelve years of SAMtools and BCFtools, GigaScience 10(2) </li>",
            "<li>Dobin A, Davis CA, Schlesinger F, Drenkow J, Zaleski C, Jha S, Batut P, Chaisson M, Gingeras TR. (2013). STAR: ultrafast universal RNA-seq aligner. Bioinformatics, 29(1), 15-21. doi: 10.1093/bioinformatics/bts635. Epub 2012 Oct 25. PMID: 23104886; PMCID: PMC3530905.</li>",
            "<li>Doherty, P., Hu, Q., Zhuang, Z., Zhang, H., Penikalapati, S., Liu, S., Liu, T. (2026). MACS3: A Peak-calling Platform for Bulk and Single-cell Regulatory Genomics, Genomics, Proteomics & Bioinformatics.</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>",
            "<li>Hunter, J. (2007). Matplotlib: A 2D Graphics Environment, Computing in Science & Engineering 9(3), 90-95.</li>",
            "<li>Langmead, B., Salzberg, S. (2012). Fast gapped-read alignment with Bowtie 2. Nat Methods 9, 357–359.</li>",
            "<li>Lawrence, M., Huber, W., Pagès, H., Aboyoun, P., Carlson, M., Gentleman, R., Morgan, M., Carey, V. (2013). “Software for Computing and Annotating Genomic Ranges.” PLoS Computational Biology, 9. doi:10.1371/journal.pcbi.1003118.</li>",
            "<li>Li H. (2013) Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM.</li>",
            "<li>Liao, Y., Smyth, G. & Shi, W. (2014). featureCounts: an efficient general-purpose program for assigning sequence reads to genomic features. Bioinformatics, 30(7):923-30.</li>",
            "<li>Kim, D., Paggi, J.M., Park, C. et al. (2019). Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. Nat Biotechnol 37, 907–915 </li>",
            "<li>Krueger, F. Trim Galore! Consistent adapter and quality trimming for FASTQ files.</li>",
            "<li>Meers, M., Tenenbaum, D., Henikoff, S. (2019). Peak calling by Sparse Enrichment Analysis for CUT&RUN chromatin profiling. Epigenetics and Chromatin 12(1):42.</li>",
            "<li>Muzellec, B., Teleńczuk, M., Cabeli, V., Andreux, M. (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis, Bioinformatics 39(9): btad547</li>",
            "<li>Pagès, H., Carlson, M., Aboyoun, P., Falcon, S., Morgan, M. (2026). txdbmaker: Tools for making TxDb objects from genomic annotations. doi:10.18129/B9.bioc.txdbmaker. R package version 1.8.0</li>",
            "<li>Pedregosa, F., Varoquaux, G., Gramfort, A., Michel, V., Thirion, B., Grisel, O., Blondel, M., Prettenhofer, P., Weiss, R., Dubourg, V., Vanderplas, J., Passos, A., Cournapeau, D., Brucher, M., Perrot, M., Duchesnay, E. (2011). Scikit-learn: Machine Learning in Python. Journal of Machine Learning Research, 12(85):2825−2830.</li>",
            "<li>Quinlan, A. & Hall, I., (2010). BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 26 (6), 841–842.</li>",
            "<li>Ramírez, F., Ryan, D., Grüning, B., Bhardwaj, V., Kilpert, F., Richter, A., Heyne, S., Dündar, F., Manke, T. (2016). deepTools2: a next generation web server for deep-sequencing data analysis. Nucleic Acids Research.</li>",
            "<li>Stovner, E., Ticó, M., Muñoz del Campo, E., Pallarès-Albanell, J., Chawla, K., Sætrom, P., Mariotti, M. (2025). Pyranges v1: a Python framework for ultrafast sequence interval operations. bioRxiv 2025.12.11.693639.</li>",
            "<li>Wang, Q., Li, M., Wu, T., Zhan, L., Li, L., Chen, M., Xie, W., Xie, Z., Hu, E., Xu, S., Yu, G. (2022). Exploring epigenomic datasets by ChIPseeker. Current Protocols 2(10): e585.</li>",
            "<li>Waskom, M., (2021). seaborn: statistical data visualization. Journal of Open Source Software, 6(60), 3021</li>",
            "<li>Zhang Q, Pell J, Canino-Koning R, Howe AC, Brown CT (2014) These Are Not the K-mers You Are Looking For: Efficient Online K-mer Counting Using a Probabilistic Data Structure. PLoS ONE 9(7): e101271.</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

// 
// Associate each data file with its control for peak calling
// 
def combineExperimentsWithControls(file_ch) {
    //Extract sample information for file channel
    def sample_extracted = file_ch.map { meta, data_file -> [[meta.condition, meta.group], meta, data_file] }

    //Move the control samples to a seperate channel
    def seperate_controls = sample_extracted.branch { _sample, meta, _file1 ->
        control: meta.target == "control"
        experiment: true
    }

    def control_ch = seperate_controls.control
    def experiment_ch = seperate_controls.experiment

    //Combine each experiment with its control
    return control_ch.combine(experiment_ch, by:0).map { _category, _control_meta, control_file, meta, data_file -> [meta, data_file, control_file] }
}