process ANNOTATION_INDEX {
    label "process_low"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/9e/9e3aee669ae52722a70ec6dd06adcb1c6c06e63b831373a7edd072a6899a7904/data' :
        'community.wave.seqera.io/library/python:3.14.6--711c2ad4d91ba321' }"

    input:
    tuple val(meta),path(annotation)

    output:
    tuple val(meta), path("Gene_index.txt"), emit: index
    tuple val("${task.process}"), val('python'), eval('python --version | sed "/Python /!d; s/.* //"'), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
        create_annotation_index.py ${annotation} --outdir .
    """

    stub:
    """
        touch "Gene_index.txt"
    """
}