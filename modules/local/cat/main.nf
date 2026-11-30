process CAT_READS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "docker.io/dsamoht/bio-utils@sha256:f0cad0d32d8d8fac7bb971736f158200cf19b4817dd796bd9d76240a054bacf2"

    input:
    // Inputs are staged in their own numbered directories so that the output can
    // never share a name with an input (sample `X` with reads `X.fastq.gz`), and
    // so that same-named files from different samples do not clash either.
    tuple val(meta), path(reads, stageAs: 'input??/*'), val(read_id_prefix)

    output:
    tuple val(meta), path("*.fastq.gz"), emit: reads
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/^Python //'"), topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // `read_id_prefix` stamps the sample name onto every read ID so that the
    // single combined Kraken2 run can be split back out per sample afterwards.
    def prefix_arg = read_id_prefix ? "--prefix ${read_id_prefix}" : ''
    """
    concatenate_reads.py \\
        ${args} \\
        ${prefix_arg} \\
        --fastq ${reads} \\
        --output ${prefix}.fastq.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.fastq.gz
    """
}
