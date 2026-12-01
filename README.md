# EpiGenator

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/schuttedb/epigenator)
[![GitHub Actions CI Status](https://github.com/schuttedb/epigenator/actions/workflows/nf-test.yml/badge.svg)](https://github.com/schuttedb/epigenator/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/schuttedb/epigenator/actions/workflows/linting.yml/badge.svg)](https://github.com/schuttedb/epigenator/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.0.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.0.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/schuttedb/epigenator)

## Introduction

**EpiGenator** is a bioinformatics pipeline that were developed to study various epigomic interactions by analysing different epigenomic assays such as RNA-seq, ATAC-seq, ChIP-seq, CUT&RUN and CUT&TAG, and combining the results into a single output file per comparison. It takes a samplesheet with Fastq files, align the files to a reference genome, call peaks, quantify the reads and perform differential analysis, before providing merged CSV files as output. It also provides an extensive QC report and multiple figures and graphs. 

>[!Note]
>Although EpiGenator is not an official nf-core pipeline, it was created using nf-core principles and best practices.

## Diagram of Pipeline with Default Parameters
![pipeline_diagram](assets/Epigenator_light.svg)

## Pipeline Summary
1) Validate Samplesheet and other input files (e.g. Reference genome, Spike-in genome, Annotation file, Blacklisted file)
2) Unzip genome files
3) Extract gene names and other metadata from annotation file.
4) Read QC ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))(Optional)
5) Remove adapter and other low-quality regions ([TrimGalore](https://github.com/FelixKrueger/TrimGalore))(Optional)
6) Seperate Protein-DNA Interaction data, Transcriptomic data and DNA Accessibility data.
7) Analyse Protein-DNA Interaction data:
   1) Index reference genome ([BWA index](https://github.com/lh3/bwa) / [Bowtie build](https://github.com/BenLangmead/bowtie2))
   2) Map reads to reference genome ([BWA mem3](https://github.com/lh3/bwa) / [Bowtie2 align](https://github.com/BenLangmead/bowtie2))
   3) Filter out poorly mapped, multi-mapped and unmapped reads ([Samtools](https://github.com/samtools/samtools))
   4) Remove blacklisted regions ([Bedtools intersect](https://github.com/arq5x/bedtools2))(Optional)
   5) Perform quality statistics of alignment ([Samtools](https://github.com/samtools/samtools))
   6) Mark/remove duplicates ([Picard](https://broadinstitute.github.io/picard/))
   7) Count number of properly mapped reads ([Samtools](https://github.com/samtools/samtools))
   8) Convert bam files to bigwig files ([Deeptools bamCoverage](https://github.com/deeptools/deepTools))
   9) Repeat steps for spike-in reads (Optional)
   10) Plot fingerprints ([Deeptools plotFingerprints](https://github.com/deeptools/deepTools)) (Optional)
   11) Convert bam files to bedgraph files ([Deeptools bamCoverage](https://github.com/deeptools/deepTools)) (If applicable)
   12) Normalise reads using spike-in information (If applicable)
   13) Determine genome size ([Khmer](https://github.com/dib-lab/khmer)) (If applicable)
   14) Call peaks ([SEACR](https://github.com/FredHutch/SEACR)) / ([MACS3](https://github.com/macs3-project/MACS))
   15) Create consensus peak set ([PyRanges1](https://github.com/pyranges/pyranges1))
   16) Quantify reads mapped to peaks in consensus peak set for each sample ([featureCounts](https://github.com/byee4/featureCounts))
   17) Create sample sheets for differential binding analysis.
   18) Perform differential binding analysis ([PyDeSEQ2](https://github.com/scverse/PyDESeq2))
   19) Convert annotation file to txdb object ([BioConductor TXDBMaker](https://github.com/Bioconductor/txdbmaker))
   20) Annotate differential peaks with gene ids ([ChIPSeeker](https://github.com/YuLab-SMU/ChIPseeker))
   21) Correct format of results, further annotate and store in tsv files.
8. Analyse RNA-seq data
   1) Index reference genome and annotation ([STAR2 genomegenerate](https://github.com/alexdobin/STAR)/[HISAT2 build](https://github.com/DaehwanKimLab/hisat2))
   2) Map reads to reference genome ([STAR2 align](https://github.com/alexdobin/STAR)/[HISAT2 align](https://github.com/DaehwanKimLab/hisat2))
   3) Filter out poorly mapped, multi-mapped and unmapped reads ([Samtools](https://github.com/samtools/samtools))
   4) Perform quality statistics of alignment ([Samtools](https://github.com/samtools/samtools))
   5) Mark/remove duplicates ([Picard](https://broadinstitute.github.io/picard/))
   6) Count number of properly mapped reads ([Samtools](https://github.com/samtools/samtools))
   7) Convert bam files to bigwig files ([Deeptools bamCoverage](https://github.com/deeptools/deepTools))
   8) Repeat steps for spike-in reads (Optional)
   9) Quantify reads mapped genes for each sample ([featureCounts](https://github.com/byee4/featureCounts))
   10) Create sample sheets for differential binding analysis.
   11) Perform differential binding analysis ([PyDeSEQ2](https://github.com/scverse/PyDESeq2))
   12) Correct format of results, further annotate and store in tsv files.
9) Analyse ATAC-seq data:
   1) Index reference genome ([BWA index](https://github.com/lh3/bwa) / [Bowtie build](https://github.com/BenLangmead/bowtie2))
   2) Map reads to reference genome ([BWA mem3](https://github.com/lh3/bwa) / [Bowtie2 align](https://github.com/BenLangmead/bowtie2))
   3) Filter out poorly mapped, multi-mapped and unmapped reads ([Samtools](https://github.com/samtools/samtools))
   4) Remove blacklisted regions ([Bedtools intersect](https://github.com/arq5x/bedtools2))(Optional)
   5) Perform quality statistics of alignment ([Samtools](https://github.com/samtools/samtools))
   6) Mark/remove duplicates ([Picard](https://broadinstitute.github.io/picard/))
   7) Count number of properly mapped reads ([Samtools](https://github.com/samtools/samtools))
   8) Convert bam files to bigwig files ([Deeptools bamCoverage](https://github.com/deeptools/deepTools))
   9) Repeat steps for spike-in reads (Optional)
   10) Plot fingerprints ([Deeptools plotFingerprints](https://github.com/deeptools/deepTools)) (Optional)
   11) Convert bam files to bedgraph files ([Deeptools bamCoverage](https://github.com/deeptools/deepTools)) (If applicable)
   12) Normalise reads using spike-in information (If applicable)
   13) Determine genome size ([Khmer](https://github.com/dib-lab/khmer)) (If applicable)
   14) Call peaks ([SEACR](https://github.com/FredHutch/SEACR)) / ([MACS3](https://github.com/macs3-project/MACS))
   15) Create consensus peak set ([PyRanges1](https://github.com/pyranges/pyranges1))
   16) Quantify reads mapped to peaks in consensus peak set for each sample ([featureCounts](https://github.com/byee4/featureCounts))
   17) Create sample sheets for differential binding analysis.
   18) Perform differential binding analysis ([PyDeSEQ2](https://github.com/scverse/PyDESeq2))
   19) Convert annotation file to txdb object ([BioConductor TXDBMaker](https://github.com/Bioconductor/txdbmaker))
   20) Annotate differential peaks with gene ids ([ChIPSeeker](https://github.com/YuLab-SMU/ChIPseeker))
   21) Correct format of results, further annotate and store in tsv files
10) Create samplesheets for merging of files
11) Merge all result files in separate tsv files according to condition comparisons
12) Compile QC report ([`MultiQC`](http://multiqc.info/))

> [!Note]
> Instead of performing peak calling, a SAF file with enhancer-gene information can be provided to quantify the aligned Protein-DNA Interaction and ATAC-seq reads (Recommended). 
> The pipeline can also be run using aligned bam files (files from step 7 (II), 8 (II) and 9 (II)), featureCounts files (files from step 7(XVI), step 8(IX) and step 9 (XVI)) or even completely analysed files (files from step 7(XXI), step 8 (XII) and step 9 (XXI)) instead of raw fastq files. 

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

### Setting up the samplesheet
First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
sample,method,target,condition,group,replicate,fastq_1,fastq_2
cr_k4me1_D0R1,cutandrun,k4me1,D0,male,1,path/to/cr_k4me1_D0R1_1.fastq.gz,path/to/cr_k4me1_D0R1_2.fastq.gz
cr_RNA_D0R1,rnaseq,rna,D0,male,1,path/to/cr_RNA_D0R1_1.fastq.gz,path/to/cr_RNA_D0R1_2.fastq.gz
cr_DNA_D0R1,atacseq,dna,D0,male,1,path/to/cr_DNA_D0R1_1.fastq.gz,path/to/cr_DNA_D0R1_2.fastq.gz
```

Each row represents a fastq file (single-end) or a pair of fastq files (paired end). The strandedness refers to the library preparation and will be automatically inferred.

| Column    | Description                                                                                                                                                                            |
| --------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`  | Unique ID for each respective sample.                                             |
| `method`  | Method used to generate the data (rnaseq, chipseq, cutandrun, cutandtag, atacseq) |
| `target`  | Name of molecule under investigation (RNA, DNA, Transcrioption factor name, Histone modification. Multiple protein targets can be analysed at the same time. The Protein-DNA Interaction controls (*i.e* the files containing genomic data that were not enriched with a target protein) must be indicated as **'control'**. If present set parameter `--protdna_controls_included` to `true` ) |
| `condition`| The experimental condition under study.                                          |
| `group`   | A second factor that cause variance in data and that should be accounted for during differential analysis. (Optional)                                                                            |
| `replicate`| Repeat number (*e.g.* 1, 2, 3 ) |
| `fastq_1` | Full path to FastQ file for Illumina short reads 1. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                             |
| `fastq_2` | Full path to FastQ file for Illumina short reads 2. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                             |

An [example samplesheet](assets/samplesheet.csv) has been provided with the pipeline.

> [!Note]
> At least two conditions with at least two replicates per condition for each method are required for the pipeline to run. The pipeline can also analyse data from only one Protein-DNA Interaction method type per run (*i.e.* Either CUT&RUN or CUT&TAG or ChIP-seq). The pipeline will, however run with data from any combination of different method types (RNA-seq, ATAC-seq and Protein-DNA Interaction). The pipeline will also work perfectly well with data from only a single method.

### Alternative samplesheets

Alternative samplesheets can be used to start running partially analysed data further down the pipeline. For more information, see [Alternative Samplesheets](docs/samplesheets.md).
### Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run epigenator --input path/to/samplesheet.csv --outdir path/to/results --genome GRCh37 -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`. (Recommended)

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run epigenator -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

### Output

When run, EpiGenator produce multiple graphs and quality reports along with the final TSV outputs. For more information, see [Output](docs/output.md).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull schuttedb/epigenator
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [EpiGenator releases page](https://github.com/schuttedb/epigenator/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use, share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
  - Run test from within epigenator directory
  - Requires 6GB RAM and 4 cores. Takes aproximately 20 to 25 minutes to run.
  - Results are stored in ./test_utils/results
  - The test data are the same used in [Nextflow Training](https://training.nextflow.io/latest/nf4_science/rnaseq/)
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a once-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```

### Parameters

The only parameters required for the pipeline to run successfully is:
- An input samplesheet (`--input` / `--bam_samplesheet` / `--count_samplesheet` / `--analysed_samplesheet`)
- Reference genome (`--genome` / `--fasta`)
- Annotation file (`--genome` / `--gtf`)
- output directory (`--outdir`)

For other paramters, see [Parameters](docs/parameters.md).

## Credits

EpiGenator was originally written by Danie Schutte.

I thank the following people for their advice and guidance in the development of this pipeline:

- **Dr Rian Pierneef** - Centre for BioInformatics and Computational Biology, Department of Biochemistry, Genetics and Microbiology, University of Pretoria, Pretoria, South Africa
- **Dr Jerolyn Naidoo** - Bioengineering and Integrated Genomics Group, Future Production: Chemicals Cluster, Council for Sientific and Industrial Research, Pretoria, South Africa


## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use EpiGenator for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->


An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
