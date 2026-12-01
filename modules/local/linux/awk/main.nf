process AWK {
    
    label "process_single"

    input:
    tuple val(meta), val(sample)

    output:
    tuple val(meta), path("*_awk.*"), emit: awk

    when:
    task.ext.when == null || task.ext.when

    script:

    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def extension = "${sample.extension}"

        """
            awk '${args}' ${sample} > ${prefix}_awk.${extension}
        """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
        """
            touch ${prefix}_sorted.${sample.extension}
        """
}