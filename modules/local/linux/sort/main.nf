process SORT {
    
    label "process_single"

    input:
    tuple val(meta), val(sample)

    output:
    tuple val(meta), path("*_sorted.{bed,bedgraph}"), emit: sorted

    when:
    task.ext.when == null || task.ext.when

    script:

    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def extension = "${sample.extension}"

        """
            sort ${args} -s ${sample} > ${prefix}_sorted.${extension}
        """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
        """
            touch ${prefix}_sorted.${sample.extension}
        """
}