process SAMPLESHEET {
    
    label "process_single"

    input:
    tuple val(meta), val(sample)
    val(header)

    output:
    tuple val(meta), path("*.csv"), emit: samplesheet

    when:
    task.ext.when == null || task.ext.when

    script:

    def prefix = task.ext.prefix ?: "${meta.id}"

        """
            echo "${header}" > ${meta.id}_samplesheet.csv
            ${sample.collect { records -> "echo ${records.join(',')} >> ${prefix}_samplesheet.csv" }.join('\n')}
        """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
        """
            touch ${prefix}_samplesheet.csv
        """
}