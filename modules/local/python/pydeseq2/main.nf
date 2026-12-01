process PYDESEQ2 {
    label "process_medium"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/95/95b63eb1b2722120915119d89a0ebd454366f8449a8bfe5b4bb67307d2ab7f7e/data' :
        'community.wave.seqera.io/library/pydeseq2_matplotlib_numpy_pandas_pruned:d92537efae96a07a' }"

    input:
    tuple val(meta), path(samplesheet), path(count_files)
    val(normalisation)

    output:
    tuple val(meta), path("*significant.csv"), emit: diffresults, optional: true
    tuple val(meta), path("*background.csv"), emit: background, optional: true
    tuple val(meta), path("*.pdf"), emit: pdf_graphs, optional: true
    tuple val(meta), path("*.png"), emit: png_graphs, optional: true
    tuple val(meta), path("*.svg"), emit: svg_graphs, optional: true
    tuple val(meta), path("*.txt"), emit: empty_files, optional: true
    tuple val("${task.process}"), val('python'), eval('python --version | sed "/Python /!d; s/.* //"'), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('pydeseq2'), eval('python -c "import pydeseq2; print(pydeseq2.__version__)"'), emit: versions_pydeseq2, topic: versions
    tuple val("${task.process}"), val('matplotlib'), eval('python -c "import matplotlib; print(matplotlib.__version__)"'), emit: versions_matplotlib, topic: versions
    tuple val("${task.process}"), val('numpy'), eval('python -c "import numpy; print(numpy.__version__)"'), emit: versions_numpy, topic: versions
    tuple val("${task.process}"), val('pandas'), eval('python -c "import pandas; print(pandas.__version__)"'), emit: versions_pandas, topic: versions
    tuple val("${task.process}"), val('seaborn'), eval('python -c "import seaborn; print(seaborn.__version__)"'), emit: versions_seaborn, topic: versions
    tuple val("${task.process}"), val('sklearn'), eval('python -c "import sklearn; print(sklearn.__version__)"'), emit: versions_sklearn, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
        run_pydeseq2.py ${samplesheet} -p ${prefix} -n ${normalisation} -t ${task.cpus} -o . ${args} 
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
        touch ${prefix}.csv
    """
}