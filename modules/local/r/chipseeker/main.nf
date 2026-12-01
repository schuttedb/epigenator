process CHIPSEEKER{
    label "process_low"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/58/58790b138b1675bd703a1744c16fea73a2e57ada25336e8eeb59fa1b11e27550/data' :
        'community.wave.seqera.io/library/bioconductor-chipseeker_bioconductor-genomeinfodb_bioconductor-genomicfeatures_bioconductor-genomicranges_pruned:bc2cf760f022c01a' }"

    input:
    tuple val(meta), path(diffresults)
    tuple val(meta1), path(annotation)

    output:
    tuple val(meta), path("*.csv"), emit: annotated
    tuple val(meta), path("*.pdf"), emit: pdf_graphs, optional: true
    tuple val(meta), path("*.png"), emit: png_graphs, optional: true
    tuple val(meta), path("*.svg"), emit: svg_graphs, optional: true
    tuple val("${task.process}"), val('R'), eval('R --version | sed "/R version /!d; s/.*n //; s/ (.*//"'), emit: versions_r, topic: versions
    tuple val("${task.process}"), val('ChIPseeker'), eval('Rscript -e "cat(as.character(packageVersion(\'ChIPseeker\')))"'), emit: versions_chipseeker, topic: versions
    tuple val("${task.process}"), val('GenomicFeatures'), eval('Rscript -e "cat(as.character(packageVersion(\'GenomicFeatures\')))"'), emit: versions_genomicfeatures, topic: versions
    tuple val("${task.process}"), val('GenomicRanges'), eval('Rscript -e "cat(as.character(packageVersion(\'GenomicRanges\')))"'), emit: versions_genomicranges, topic: versions
    tuple val("${task.process}"), val('GenomeInfoDb'), eval('Rscript -e "cat(as.character(packageVersion(\'GenomeInfoDb\')))"'), emit: versions_genomeinfodb, topic: versions
    tuple val("${task.process}"), val('optparse'), eval('Rscript -e "cat(as.character(packageVersion(\'optparse\')))"'), emit: versions_optparse, topic: versions
    tuple val("${task.process}"), val('ggupset'), eval('Rscript -e "cat(as.character(packageVersion(\'ggupset\')))"'), emit: versions_ggupset, topic: versions
    tuple val("${task.process}"), val('ggimage'), eval('Rscript -e "cat(as.character(packageVersion(\'ggimage\')))"'), emit: versions_ggimage, topic: versions
    tuple val("${task.process}"), val('BiocManager'), eval('Rscript -e "cat(as.character(BiocManager::version()))"'), emit: versions_biocmanager, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
        chipseeker.R  -d ${diffresults} -a ${annotation} -p ${prefix} ${args} --outdir .
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
        touch ${prefix}.csv
    """
}
