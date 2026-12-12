process NAMESORT_READS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.bam"), emit: bam
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // FASTQ.gz -> unaligned BAM sorted by read name, keeping all header tags (the input has already
    // been reduced to --keep_tags). This is the input order modkit repair needs: samtools sort -n.
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // memory per sort thread, leaving headroom for samtools import
    def mem_per_thread = task.memory ? "-m ${Math.max(256, (task.memory.toMega() * 0.75 / task.cpus) as int)}M" : ''
    if ("${reads}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    set -o pipefail
    samtools import -T '*' -0 ${reads} \\
        | samtools sort -n \\
            ${args} \\
            --threads ${task.cpus} \\
            ${mem_per_thread} \\
            -T ${prefix}.tmp \\
            -o ${prefix}.bam
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bam
    """
}
