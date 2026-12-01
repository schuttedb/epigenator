process FILTER_TIE_BREAKERS{
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e9/e994bf4eb3731150511a14f5706b7bdfd64df1b6d40898fff334286c027e0859/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.24--d697cfb9dce007cd'}"

    input:
    tuple val(meta), path(input)

    output:
    tuple val(meta), path("*.bam"), emit: bam

    when:
    task.ext.when == null || task.ext.when

    script:

    prefix = task.ext.prefix ?: "${meta.id}"
    def include_pattern = (meta.aligner == 'star' || meta.aligner == 'hisat2') ? "^@|NH:i:1" : "."
    def exclude_pattern = "DO_NOT_MATCH_ANY_PATTERN"
    
    if (meta.aligner == 'bwa')     { exclude_pattern = "XA:Z:|SA:Z:" }
    if (meta.aligner == 'bowtie2') { exclude_pattern = "XS:i:" }
    if (meta.aligner == 'hisat2')  { exclude_pattern = "ZS:i:" }

    """
    samtools view -h ${input} | grep -E "${include_pattern}" | grep -v -E "${exclude_pattern}" | samtools view -b - > ${prefix}_strict_unique.bam
    """

    stub:
    """
    touch ${prefix}_strict_unique.bam
    """

}