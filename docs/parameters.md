# EpiGenator: Parameters

## Introduction

This document describes all the parameters for the pipeline.

| **Parameter** | **Description** | **Type** | **Options** |**Default**
| ------------------| -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------|----------|---------|
|**Global parameters**|Parameters for global control of the pipeline||||
|`--run_protdna`|Perform Protein DNA Interaction analysis.|boolean|[ true, false]|True|
|`--run_rnaseq`|Peform RNA-seq analysis.|boolean|[ true, false]|True|
|`--run_atacseq`|Peform ATAC-seq analysis.|boolean|[ true, false]|True|
|`--maximum_memory`|The maximum amount of memory available in GB.|integer| ||
|`--maximum_cpus`|The maximum number of CPUS available.|integer| ||
|**Input/output options**|Define where the pipeline should find input data and save output data.||||
|`--input`|Path to comma-separated file containing information about the samples in the experiment.|string| ||
|`--outdir`|The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.|string| ||
|`--bam_samplesheet`|Sample sheet containing bam files|string| ||
|`--count_samplesheet`|Sample sheet containing quantification data|string| ||
|`--analysed_samplesheet`|Sample sheet containing analysed data|string| ||
|`--email`|Email address for completion summary.|string| ||
|`--multiqc_title`|MultiQC report title. Printed as page header, used for filename if not otherwise specified.|string| ||
|**Reference genome options**|Reference genome related files and options required for the workflow.||||
|`--genome`|Name of iGenomes reference.|string| ||
|`--spike_in_genome`|Name of iGenomes spike-in.|string| ||
|`--fasta`|Path to FASTA genome file.|string| ||
|`--gtf`|Path to GTF annotation file.|string| ||
|`--blacklist`|Path to Blacklist file.|string| ||
|`--spike_in_fasta`|Path to Spike-in FASTA genome file.|string| ||
|`--spike_in_gtf`|Path to Spike-in GTF annotation file.|string| ||
|`--spike_in_all`|Whether to perform spike-in normalisation for all pipelines or not.|boolean|[ true, false]|False|
|`--spike_in_protdna`|Whether to perform spike-in normalisation for Protein-DNA Interaction pipeline.|boolean|[ true, false]|False|
|`--spike_in_rnaseq`|Whether to perform spike-in normalisation for RNA-seq pipeline.|boolean|[ true, false]|False|
|`--spike_in_atacseq`|Whether to perform spike-in normalisation for ATAC-seq pipeline.|boolean|[ true, false]|False|
|`--igenomes_ignore`|Do not load the iGenomes reference config.|boolean|[ true, false]|False|
|`--igenomes_base`|The base path to the igenomes reference files.|string| |s3://ngi-igenomes/igenomes/|
|**Quality control options**|Parameters for performing quality control||||
|`--skip_fastqc`|Whether to perform FastQC.|boolean|[ true, false]|False|
|`--skip_trimming`|Whether to perform read trimming.|boolean|[ true, false]|False|
|`--mark_dups`|Whether to mark duplicates.|boolean|[ true, false]|True|
|`--delete_dups`|Whether to delete duplicates.|boolean|[ true, false]|False|
|`--deeptools_stats`|Whether to calculate bam statistics.|boolean|[ true, false]|True|
|`--clip_r1`|Trim n bp from the 5' end of read 1.|integer| ||
|`--clip_r2`|Trim n bp from the 5' end of read 2.|integer| ||
|`--three_prime_clip_r1`|Trim n bp from the 3' end of read 1.|integer| ||
|`--three_prime_clip_r2`|Trim n bp from the 3' end of read 2.|integer| ||
|`--adapter`|Adapter type used for sequencing.|string| ||
|`--cutoff`|Phred cutoff score.|integer| |20|
|`--nextseq`|Whether to treat trailing Gs as low-quality before applying the Phred cutoff.|boolean|[ true, false]|False|
|**Alignment options**|Parameters for performing alignment||||
|`--protdna_aligner`|Which aligner to use for Protein-DNA Interaction data.|string|['bwa', 'bowtie']|bwa|
|`--rnaseq_aligner`|Which aligner to use for RNA-seq.|string|['star', 'hisat']|star|
|`--atacseq_aligner`|Which aligner to use for ATAC-seq.|string|['bwa', 'bowtie']|bwa|
|`--bowtie_alignment_type`|Indicates whether Bowtie must perform local or global alignment.|string|['end-to-end', 'local']|end-to-end|
|`--bowtie_sensitivity`|Indicates the sensitivity of the alignment by Bowtie.|string|['very-fast', 'fast', 'sensitive', 'very-sensitive']|sensitive|
|**Bigwig options**|Parameters for creating bigwig files||||
|`--bigwigs`|Whether to create bigwig files.|boolean|[ true, false]|True|
|`--bin_size`|Bin sizes for the output of the bigwig/bedgraph file.|integer| |20|
|`--deeptools_normalise`|Method used for normalisation by deeptools.|string|['RPKM', 'CPM', 'BPM', 'RPGC']|BPM|
|`--smooth_length`|Window used to average the number of reads.|integer| |60|
|`--fragment_size`|Extend reads to fragment size.|integer| |150|
|`--center_reads`|Indicate whether to center reads.|boolean|[ true, false]|True|
|**Peak calling options**|Define parameters for performing peak calling||||
|`--protdna_controls_included`|Whether controls were included for Protein-DNA Interaction data to call peaks against.|boolean|[ true, false]|False|
|`--atacseq_controls_included`|Whether controls were included for ATAC-seq data to call peaks against.|boolean|[ true, false]|False|
|`--protdna_peakcaller`|Whether to use SEACR or MACS for Protein-DNA Interaction peak calling.|string|['seacr', 'macs']||
|`--atacseq_peakcaller`|Whether to use SEACR or MACS for ATAC-seq peak calling.|string|['seacr', 'macs']||
|`--effective_gsize`|Effective genome size.|string| ||
|`--kmer_size`|Size of kmer that should be used when calculating effective genome size.|integer| |100|
|`--peak_type`|Indicate whether peaks are broad/narrow.|string|['narrow', 'broad']|narrow|
|`--peak_sensitivity`|How strict the filtering should be when identifying peaks.|string|['relaxed', 'stringent']|relaxed|
|`--seacr_threshold`|Cut-off threshold for Seacr.|number| |0.01|
|**Consensus peak options**|Define parameters for creating consensus peak files||||
|`--distance`|The distance (in bp) that may separate two peaks while still considering the peaks as overlapping.|integer| |0|
|`--protdna_consensus_peaks`|Path to existing consensus peak file for Protein-DNA Interaction data.|string| ||
|`--atacseq_consensus_peaks`|Path to existing consensus peak file for ATAC-seq data.|string| ||
|`--skip_chipseeker`|Whether to perform peak annotation using ChIPSeeker.|boolean|[ true, false]|False|
|**Filtering and normalisation options**|Define cut-off values and normalisation methods used by respective modules when analysing data||||
|`--mapping_score`|Minimum mapping score below which reads are filtered out.|integer| |30|
|`--protdna_pydeseq2_norm`|Indicate which normalisation method to use for Protein-DNA Interaction data.|string|['spike-in', 'total', 'peaks', 'background', 'mr']|mr|
|`--rnaseq_pydeseq2_norm`|Indicate which normalisation method to use for RNA-seq data.|string|['spike-in', 'total', 'peaks', 'background', 'mr']|mr|
|`--atacseq_pydeseq2_norm`|Indicate which normalisation method to use for ATAC-seq data.|string|['spike-in', 'total', 'peaks', 'background', 'mr']|mr|
|`--alpha`|The cut-off significance values.|number| |0.05|
|**Graph options**|Indicate which tools should generate graphs||||
|`--pydeseq2_graphs`|Indicate whether pydeseq2 should generate graphs.|boolean|[ true, false]|True|
|`--chipseeker_graphs`|Indicate whether ChIPSeeker should generate graphs.|boolean|[ true, false]|True|
|`--seaborn_style`|The style used by seaborn to generate graphs.|string|['white', 'dark', 'whitegrid', 'darkgrid', 'ticks']|white|
|`--seaborn_context`|The context in which the graphs generated by Seaborn will be used.|string|['notebook', 'talk', 'paper', 'poster']|notebook|
|`--graph_height`|Height of graphs generated during differential analysis.|integer| |21|
|`--graph_width`|Width of the graphs generated during differential analysis.|integer| |21|
|`--measuring_unit`|Unit for measuring graph dimensions.|string|['cm', 'in', 'px']|cm|
|`--graph_format`|File format for saving graphs.|string|['pdf', 'png', 'svg']|pdf|
|**Early exit options**|||||
|`--exit_after_fastqc`|Run pipeline up to fastqc and exit.|boolean|[ true, false]|False|
|`--exit_after_trimming`|Run pipeline up to trimming and exit.|boolean|[ true, false]|False|
|`--exit_after_alignment`|Run pipeline up to alignment and exit.|boolean|[ true, false]|False|
|`--exit_after_bamstats`|Run pipeline up to bam statistics generation and exit.|boolean|[ true, false]|False|
|`--exit_after_peakcalling`|Run pipeline up to peak calling and exit.|boolean|[ true, false]|False|
|`--exit_after_quantification`|Run pipeline up to read quantification and exit.|boolean|[ true, false]|False|
|`--exit_after_pydeseq2`|Run pipeline up to pydeseq2 and exit.|boolean|[ true, false]|False|
|**Institutional config options**|Parameters used to describe centralised config profiles. These should not be edited.||||
|`--custom_config_version`|Git commit id for Institutional configs.|string| |master|
|`--custom_config_base`|Base directory for Institutional configs.|string| |https://raw.githubusercontent.com/nf-core/configs/master|
|`--config_profile_name`|Institutional config name.|string| ||
|`--config_profile_description`|Institutional config description.|string| ||
|`--config_profile_contact`|Institutional config contact information.|string| ||
|`--config_profile_url`|Institutional config URL link.|string| ||
|**Storage options**|Whether to save specified intermediate files or not.||||
|`--save_fastqc`|Whether to save the fastqc reports or not.|boolean|[ true, false]|False|
|`--save_trimmed`|Whether to save TrimGalore output or not.|boolean|[ true, false]|False|
|`--save_bam`|Whether to save intermediary bam files or not.|boolean|[ true, false]|False|
|`--save_bedgraph`|Whether to save bedgraph files or not.|boolean|[ true, false]|False|
|`--save_bed`|Whether to save peak calling bed files.|boolean|[ true, false]|False|
|`--save_consensus_peaks`|Whether to save the consensus peak files or not.|boolean|[ true, false]|False|
|`--save_featurecounts`|Whether to save featurecounts output or not|boolean|[ true, false]|False|
|`--save_samplesheets`|Whether to save the samplesheets created during run of pipeline.|boolean|[ true, false]|False|
|**Generic options**|Less common options for the pipeline, typically set in a config file.||||
|`--version`|Display version and exit.|boolean|[ true, false]|False|
|`--publish_dir_mode`|Method used to save pipeline results to output directory.|string|['symlink', 'rellink', 'link', 'copy', 'copyNoFollow', 'move']|copy|
|`--email_on_fail`|Email address for completion summary, only when pipeline fails.|string| ||
|`--plaintext_email`|Send plain-text email instead of HTML.|boolean|[ true, false]|False|
|`--max_multiqc_email_size`|File size limit when attaching MultiQC reports to summary emails.|string| |25.MB|
|`--monochrome_logs`|Do not use coloured log outputs.|boolean|[ true, false]|False|
|`--multiqc_config`|Custom config file to supply to MultiQC.|string| ||
|`--multiqc_logo`|Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file.|string| ||
|`--multiqc_methods_description`|Custom MultiQC yaml file containing HTML including a methods description.|string| ||
|`--validate_params`|Boolean whether to validate parameters against the schema at runtime.|boolean|[ true, false]|True|
|`--pipelines_testdata_base_path`|Base URL or local path to location of pipeline test dataset files.|string| |https://raw.githubusercontent.com/nf-core/test-datasets/|
|`--trace_report_suffix`|Suffix to add to the trace report filename. Default is the date and time in the format yyyy-MM-dd_HH-mm-ss.|string| ||
|`--help`|Display the help message.|['boolean', 'string']| ||
|`--help_full`|Display the full detailed help message.|boolean|[ true, false]|False|
|`--show_hidden`|Display hidden parameters in the help message (only works when --help or --help_full are provided).|boolean|[ true, false]|False|

> [!TIP]
> For more detailed information: Run parameter --help_full

> [!NOTE]
> Make sure that the Fasta reference file and the Gtf anotation file are compatible with one another (*i.e* Name the chromosomes in the same way.)