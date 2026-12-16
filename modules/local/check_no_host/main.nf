process CHECK_NO_HOST {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path(bam, includeInputs: true), path(bai, includeInputs: true), emit: bam
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Guard for a prebuilt --minimap2_index without --host_fasta: if the index was the combined
    // reference + host one, the BAM has host_* contigs and host reads would be kept. Reads the
    // header only; passes the BAM through unchanged.
    """
    if samtools view -H ${bam} | grep -q \$'^@SQ\\tSN:host_'; then
        echo "ERROR: ${bam.name} has host_* contigs: --minimap2_index is a combined reference + host index." >&2
        echo "Add --host_fasta (the same host genome) to remove the host reads, or use an index of the reference alone." >&2
        exit 1
    fi
    """

    stub:
    """
    """
}
