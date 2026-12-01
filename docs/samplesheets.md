# EpiGenator: Alternative Samplesheets

## Introduction

This document describes the alternative samplesheets that can be used to start running data farther down the pipeline.

`bam_samplesheet.csv`:

```csv
sample,method,target,condition,group,replicate,single_end,reference_bam,spike_in_bam
cr_k4me1_D0R1,cutandrun,k4me1,D0,male,1,false,path/to/cr_k4me1_D0R1.bam,path/to/cr_k4me1_D0R1_SP.bam
cr_RNA_D0R1,rnaseq,rna,D0,male,1,false,path/to/cr_RNA_D0R1.bam,path/to/cr_RNA_D0R1_SP.bam
cr_DNA_D0R1,atacseq,dna,D0,male,1,false,path/to/cr_DNA_D0R1.bam,path/to/cr_DNA_D0R1_SP.bam
```

| Column    | Description                                                                                                                                                                            |
| --------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`  | Unique ID for each respective sample.                                             |
| `method`  | Method used to generate the data (rnaseq, chipseq, cutandrun, cutandtag, atacseq) |
| `target`  | Name of molecule under investigation (RNA, DNA, Transcription factor name, Histone modification. Multiple protein targets can be analysed at the same time. The Protein-DNA Interaction controls (*i.e* the files containing genomic data that were not enriched with a target protein) must be indicated as **'control'** ) |
| `condition`| The experimental condition under study.                                          |
| `group`   | A second factor that cause variance in data and that should be accounted for during differential analysis. (Optional)                                                                            |
| `replicate`| Repeat number (*e.g.* 1, 2, 3 )|
| `single_end`| Whether single-end or paired-end sequencing were performed (true / false) |
| `reference_bam` | Full path to bam files containing reads aligned to reference genome.                                           |
| `spike_in_bam` | Full path to bam files containing reads alligned to spike-in genome. (Optional)

An [example samplesheet](../assets/bam_samplesheet.csv) has been provided with the pipeline.

> [!Note]
> Use --bam_samplesheet path/to/bam_samplesheet.csv instead of --input path/to/samplesheet.csv.

`counts_samplesheet.csv`

```csv
sample,method,target,condition,group,replicate,counts,spike_in_counts,files
cr_k4me1_D0R1,cutandrun,k4me1,D0,male,1,2073,162,path/to/cr_k4me1_D0R1.featureCounts.tsv
cr_RNA_D0R1,rnaseq,rna,D0,male,1,3091,95,path/to/cr_RNA_D0R1.featureCounts.tsv
cr_DNA_D0R1,atacseq,dna,D0,male,1,1999,287,path/to/cr_DNA_D0R1.featureCounts.tsv
```

| Column    | Description                                                                                                                                                                            |
| --------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`  | Unique ID for each respective sample.                                             |
| `method`  | Method used to generate the data (rnaseq, chipseq, cutandrun, cutandtag, atacseq) |
| `target`  | Name of molecule under investigation (RNA, DNA, Transcription factor name, Histone modification. Multiple protein targets can be analysed at the same time. The Protein-DNA Interaction controls (*i.e* the files containing genomic data that were not enriched with a target protein) must be indicated as **'control'** ) |
| `condition`| The experimental condition under study.                                          |
| `group`   | A second factor that cause variance in data and that should be accounted for during differential analysis. (Optional)                                                                            |
| `replicate`| Repeat number (*e.g.* 1, 2, 3 )|
| `counts`| Number of reads aligned to reference genome |
| `spike_in_counts`| Number of reads aligned to spike-in genome (optional)|
| `files` | Full path to featureCounts files.                                           |

An [example samplesheet](../assets/counts_samplesheet.csv) has been provided with the pipeline.

> [!Note]
> Use --count_samplesheet path/to/counts_samplesheet.csv instead of --input path/to/samplesheet.csv.

`analysed_samplesheet.cvs`

```csv
sample,target,comparison,files
D2_vs_D0_k4me1,k4me1,D2_vs_D0,path/to/d2_vs_d0_k4me1.tsv
D2_vs_D0_rna,rna,D2_vs_D0,path/to/d2_vs_d0_rna.tsv
D2_vs_D0_dna,dna,D2_vs_D0,path/to/d2_vs_d0_dna.tsv
```

| Column    | Description                                                                                                                                                                            |
| --------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`  | Unique ID for each respective sample.                                             |
| `target`  | Name of molecule under investigation (RNA, DNA, Transcrioption factor name, Histone modification) |
| `comparison`| The experimental conditions that were compared.                                          |
| `files` | Full path to annalysed tsv files.                                           |

An [example samplesheet](../assets/analysed_samplesheet.csv) has been provided with the pipeline.

> [!Note]
> Use --analysed_samplesheet path/to/analysedS_samplesheet.csv instead of --input path/to/samplesheet.csv.
