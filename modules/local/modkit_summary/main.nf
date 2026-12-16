process MODKIT_SUMMARY {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/65/65e515e445d31be38188af5fe636e71af18abc601afacf80e9021a4752da6332/data'
        : 'community.wave.seqera.io/library/ont-modkit:0.6.4--0c623277f8775a30'}"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.modkit_summary.tsv"), emit: summary
    tuple val("${task.process}"), val('modkit'), eval("modkit --version | sed 's/modkit //'"), emit: versions_modkit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Fraction of base-modification calls per modification on a sample of reads (QC only:
    // flags samples basecalled without a modification model, or with a different one).
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    modkit summary \\
        --tsv \\
        ${args} \\
        --threads ${task.cpus} \\
        --log-filepath ${prefix}.modkit_summary.log \\
        ${bam} \\
        > ${prefix}.modkit_summary.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf "mod_bases\\t\\ntotal_reads_used\\t0\\n" > ${prefix}.modkit_summary.tsv
    """
}
