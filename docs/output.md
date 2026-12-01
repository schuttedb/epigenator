# EpiGenator: Output

## Introduction

This document describes the output produced by the pipeline. 
The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Bedtools](#bedtools) - Bam files with blacklisted regions removed. (Optional)
- [Bowtie2](#bowtie2) - Aligned bam files. (Optional)
- [BWAMEM3](#bwamem3) - Aligned bam files. (Optional)
- [ChIPSeeker](#chipseeker) - Annotated CSV files and graphs.
- [Consensus](#consensus) - Consensus peak regions. (Optional)
- [Deeptools](#deeptools) - BigWig, Bedgraph and graph files. (Optional)
- [FastQC](#fastqc) - Raw read QC. (Optional)
- [Filter](#filter) - Aligned bam files with poorly mapped reads removed. (Optional)
- [GeneFormatter](#geneformatter) - TSV files with the correct format for merging.
- [Hisat2](#hisat2) - Aligned bam files. (Optional)
- [MACS3](#macs3) - Bed files with called peaks (Optional)
- [Merge](#merge) Merged TSV files
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline.
- [Picard](#picard) - Bam files with duplicates marked or removed. (Optional)
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution.
- [PyDeSeq2](#pydeseq2) - Differential analysis results.
- [Samplesheets](#samplesheets) - Samplesheets containing metadata and files for downstream processes. (Optional)
- [Samtools](#samtools) - Bam index files and alignment statistics (Optional)
- [SEACR](#seacr) - Bed files with called peaks (Optional)
- [Star](#star) - Aligned bam files. (Optional)
- [Subread](#subread) - Quantified featureCounts.tsv files (Optional)
- [Trimgalore](#trimgalore) - Trim adapter regions and poorly sequenced bases.

### Bedtools

<details markdown="1">
<summary>Output files</summary>

- `bedtools/`
  - `*_bl_filtered.bam`: Bam files containing blacklist filtered reads.

</details>

[Bedtools](https://bedtools.readthedocs.io/_/downloads/en/latest/pdf/) is used to remove reads mapped to blacklisted regions from bam files before downstream analysis.

### Bowtie2

<details markdown="1">
<summary>Output files</summary>

- `bowtie2/`
  - `*.bam`: Bam files containing aligned reads.

</details>

[Bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml) is used to map raw reads to a reference genome.

### BWAMEM3

<details markdown="1">
<summary>Output files</summary>

- `bwamem3/`
  - `*.bam`: Bam files containing aligned reads.

</details>

[BWA mem3](https://bio-bwa.sourceforge.net/bwa.shtml) is used to map raw reads to a reference genome.

### ChIPSeeker

<details markdown="1">
<summary>Output files</summary>

- `chipseeker/comparison/`
  - `*_annotated.csv`: Differential analysis results annotated with gene names and meta data.
  - `*_distplot.[pdf,png,svg]`: Graphs indicating peak distances from TSS.
  - `*_pie.[pdf,png,svg]`: Graphs indicating genic locations of peaks.
  - `*_upset.[pdf,png,svg]`: Graphs indicating peak counts for respective genic locations.

</details>

[ChIPSeeker](https://bioc.r-universe.dev/ChIPseeker/doc/manual.pdf) is used to annotated significant peaks from differential analysis with gene names and other meta data.

### Consensus

<details markdown="1">
<summary>Output files</summary>

- `consensus/`
  - `*_peakset.saf`: SAF files containing consensus peaks for respective targets.

</details>

[Consensus](https://pyranges.readthedocs.io/en/master/tutorial.html) is used to merge called peaks to form consensus peaks for each respective target.

### Deeptools

<details markdown="1">
<summary>Output files</summary>

- `deeptools/`
  - `Bedgraph/*.bedgraph`: Bedgraph files summarising aligned reads for peak calling by SEACR.
  - `Bigwig/*.bigWig`: Bigwig files summarising alligned reads for visualizing with IGV and other genome browsers.
  - `Fingerprint/*.plotFingerprint.pdf`: Graphs showing fingerprint of enzyme used to cleave DNA during wetlab data generation.
  - `Fingerprint/*.plotFingerprint.qcmetrics.txt`: Statistics used to generate fingerprint plot.
  - `Fingerprint/*.plotFingerprint.raw.txt`: Raw data used to generate fingerprint plot.
</details>

[Deeptools](https://deeptools.readthedocs.io/en/latest/) is used to summarise bam files and calculate certain statistics. The bedgraph files is used downstream by SEACR, while the bigwig files can be used to visually explore the data using IGV and other genome browsers. The fingerprint plot indicates how effective the enzyme targeted its target, whether protein or open DNA regions.

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

### Filter

<details markdown="1">
<summary>Output files</summary>

- `filter/`
  - `*_st_filtered.bam`: Bam files containing properly mapped reads.

</details>

[Samtools](https://www.htslib.org/doc/samtools-view.html) is used to remove poorly mapped and unmapped reads from the bam files.

###  GeneFormatter

<details markdown="1">
<summary>Output files</summary>

- `geneformatter/comparison/`
  - `*.tsv`: Annotated peaks with the correct format for merging.

</details>

[GeneFormatter](../bin/correct_gene_format.py) is used to correct the format of the annotated differential results for merging.

### HISAT2

<details markdown="1">
<summary>Output files</summary>

- `hisat2/`
  - `*.bam`: Bam files containing aligned reads.
  - `*.log`: Text files containing log statistics.

</details>

[Hisat2](https://daehwankimlab.github.io/hisat2/manual/) is used to map raw reads to a reference genome.

### MACS3

<details markdown="1">
<summary>Output files</summary>

- `macs3/`
  - `*.broadPeak`: Bed file containing broad peaks.
  - `*.NarrowPeak`: Bed file containing narrow peaks.
  - `*.gappedPeak`: Bed file containing peaks accomodating gaps such as splice sites.
  - `*.XLS`: Textfile summarising called peaks.

</details>

[MACS3](https://macs3-project.github.io/MACS/index.html) is used to call peaks from bam files.

###  Merge

<details markdown="1">
<summary>Output files</summary>

- `merge/`
  - `*.tsv`: Final TSV output containing annotated differential results from differeent data generation methods merged together.

</details>

[Merge](../bin/merge_files.py) is used to merge the different annotated differential results into a single tsv file for each respective comparison. For structure, see [Structure](#structure).

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Picard

<details markdown="1">
<summary>Output files</summary>

- `picard/`
  - `*_dups_checked.bam`: Bam files with duplicates marked or removed.
  - `*_dups_checked.bai`: Index files of the checked bam files.
  - `*_dups_checked.metrics.txt`: Text files containing Picard statistics.
  - `*_groups_added.bam`: Bam files with aligened reads devided into groups.

</details>

[Picard](https://broadinstitute.github.io/picard/command-line-overview.html) is used to mark and even remove duplicate reads from the bam files.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.

### PyDeSeq2

<details markdown="1">
<summary>Output files</summary>

- `pydeseq2/comparison/`
  - `*_significant.csv`: Differential analysis results (significant peaks only).
  - `*_background.csv`: Comaprison results for all peaks.
  - `*_Available_Norm_Factors.[pdf,png,svg]`: Heatmaps showing comparisons of different normalisation factors for each target.
  - `*_Correlation_Heatmap.[pdf,png,svg]`: Heatmaps showing correlations between diffrernt samples.
  - `*_Boxplot.[pdf,png,svg]`: Boxplots showing log2 normalised counts for each condition along with the number of significantly upregulated and downregulated genes.
  - `_Gene_Expression_Heatmaps.[pdf,png,svg]`: Heatmaps showing gene clustering for each target.
  - `_MA_PLOT.[pdf,png,svg]`: Scatter plots, plotting log2 fold change against mean normalized count.
  - `_PCA_PLOT.[pdf,png,svg]`: PCA plots for each target and comparison.
  - `_Volcanoe_PLOT.[pdf,png,svg]`: Volcanoe plots for each comparison.
  - `_empty_files.txt`: Text files containing comparisons that had less than three significant diffirential genes.


</details>

[PyDeSeq2](https://pydeseq2.readthedocs.io/en/stable/auto_examples/index.html) is to perform differential analysis between different conditions.

###  Samplesheets

<details markdown="1">
<summary>Output files</summary>

- `samplesheet/`
  - `*.csv`: Samplesheets for use further down in the pipeline.

</details>

[Samplesheets](../modules/local/linux/samplesheet_create/main.nf) is used to generate samplesheets that can be used by PyDeSeq2 and Merge.

### Samtools

<details markdown="1">
<summary>Output files</summary>

- `filter/`
  - `/Flagstat/*.flagstat`: Flag statistics of the aligned reads.
  - `/IDXstats/*.idxstats`: IDX statistics of the aligned reads.
  - `/Index/*.bai`: Indexes of the bam files.
  - `/Sorted/*.sorted.bam`: Sorted bam files with aligned reads.
  - `/Stats/*.stats`: Statistics of the aligned reads.

</details>

[Samtools](https://www.htslib.org/doc/samtools.html) is used to sort and index the bam files as well as generating alignment statistics.

### SEACR

<details markdown="1">
<summary>Output files</summary>

- `seacr/`
  - `*.bed`: Bed file containing called peaks.

</details>

[SEACR](https://hpc.nih.gov/apps/SEACR.html) is used to call peaks from bam files.

### STAR

<details markdown="1">
<summary>Output files</summary>

- `star/`
  - `*.bam`: Bam files containing aligned reads.
  - `*.Log.final.out`: Text files containing log statistics.
  - `*.Log.out`: Text files containing run statistics.
  - `*.Log.progress.out`: Text files containing run information.
  - `*.SJ.out.tab`: Text files containing information on Splice junctions.

</details>

[STAR](https://physiology.med.cornell.edu/faculty/skrabanek/lab/angsd/lecture_notes/STARmanual.pdf) is used to map raw reads to a reference genome.

### Subread

<details markdown="1">
<summary>Output files</summary>

- `subread/`
  - `*.featureCounts.tsv`: TSV files containing quantified peak information.

</details>

[FeatureCounts](https://subread.sourceforge.net/featureCounts.html) is used to count the number of reads mapped to each respective peak.

### Trimgalore

<details markdown="1">
<summary>Output files</summary>

- `trimgalore/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.
  - `*.fq.gz`: Fastq files with trimmed reads.
  - `*.fastq.gz_trimming_report.txt`: Text files containing logistics on the trimming that was performed.

</details>

[Trimgalore](https://www.trimgalore.com/quickstart/) is used to remove adapter regions and poorly sequenced bases from raw reads.

> [!Note]
> All the files stored in folders with name 'significant' contains the peaks that were significantly differentially expressed, whereas the files stored in folders with name 'background' contains all the peaks contained in the consensus peak files, but now associated with gene names, IDs and other metadata. All the files stored in folders with name 'primary' only contain the primary genes identfied by ChIPSeeker, whereas all the files stored in folders with name 'all' contain all the genes that overlapped the peaks. 

## Final Output Structure

The structure of the final tsv results files produced by merging the corrected annotated differential files. These files can be used for further downstream analysis such as gene ontology.

`merge/*.tsv`

### Structure

| Column    | Description |
| --------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| GeneID | Ensemble ID of gene |
| Target | Name of molecule under investigation |
| GeneName | Common name of gene |
| GeneType | Type of gene (*e.g.* protein coding, lnc, pseudogene, etc.) |
| Chr | Chromosome where feature is found (gene/peak) |
| Start | Start position of feature (gene/peak) |
| End | End position of feature (gene/peak) |
| Strand | Strand orientation of feature (gene/peak) |
| Length | Length of feature (gene/peak) |
| BaseMean | Average count of feature across all samples (gene/peak) |
| Log2FoldChange| Magnitude of change of expression/binding from condition 1 to condition 2 (gene/peak) |
| LfcSE | Log2 fold change standard error |
| Stat | Test statistic |
| Pvalue | Significancse value |
| Padj | Adjusted significance value |
| GeneStart | Start of gene associated with peak |
| GeneEnd | End of gene associated with peak |
| GeneLength | Length of gene associated with peak |
| GeneStrand | Orientation of gene associated with peak |
| GenePeakId | Custom name of peak |
| DistanceToTSS | Distance in bases of peak from transcription start site of associated gene |
| Annotation | Location of peak (*e.g.* Promotor, Exon, Intron, etc) (Only in Merge Primary)|
| FlankGeneIds | Ensemble Ids of other genes overlapping the peak (Only in Merge Primary)|
| FlankGeneDist | Distance of peak from TSS of other genes overlapping the peak (Only in Merge Primary)|
| Identification | Primary or secondary association with peak (Only in Merge All)|
