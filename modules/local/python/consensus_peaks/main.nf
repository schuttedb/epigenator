process CONSENSUS_PEAKS {
    label "process_low"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3a/3ad58d2035c3492a6ef025b50b06f60c4c8f2680a177be3b359d7c42a6c295ba/data' :
        'community.wave.seqera.io/library/pyranges1_python:8f8b44d4f1f77e88' }"

    input:
    tuple val(meta), path(samplesheet), path(bed_file_list)

    output:
    tuple val(meta), path("*.saf"), emit: peaks
    tuple val("${task.process}"), val('python'), eval('python --version | sed "/Python /!d; s/.* //"'), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('pyranges1'), eval('python -c "import pyranges1; print(pyranges1.__version__)"'), emit: versions_pyranges1, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
        echo $bed_file_list
        create_consensus_peak_files.py '${samplesheet}' --outdir . --id ${prefix} ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
        touch ${prefix}_consensus_peakset.saf
    """
}