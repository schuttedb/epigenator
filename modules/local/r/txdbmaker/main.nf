process TXDBMAKER{
    label "process_low"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/50/501b0e6d47337a6724f71d6be1f3ea803a417a00bce7e91f16ba8375c0211b8b/data' :
        'community.wave.seqera.io/library/bioconductor-txdbmaker_r-base_r-biocmanager_r-optparse:ba832bfa9b1e43d5' }"

    input:
    tuple val(meta), path(annotation)

    output:
    tuple val(meta), path("txdb.sqlite"), emit: txdb
    tuple val("${task.process}"), val('R'), eval('R --version | sed "/R version /!d; s/.*n //; s/ (.*//"'), emit: versions_r, topic: versions
    tuple val("${task.process}"), val('txdbmaker'), eval('Rscript -e "cat(as.character(packageVersion(\'txdbmaker\')))"'), emit: versions_txdbmaker, topic: versions
    tuple val("${task.process}"), val('optparse'), eval('Rscript -e "cat(as.character(packageVersion(\'optparse\')))"'), emit: versions_optparse, topic: versions
    tuple val("${task.process}"), val('BiocManager'), eval('Rscript -e "cat(as.character(BiocManager::version()))"'), emit: versions_biocmanager, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
        txdbmaker.R  --annotation ${annotation} --outdir .
    """

    stub:
    """
        touch "txdb.sqlite"
    """
}
