process COMBINE_REFERENCE {
    tag "${fasta.name} + ${host_fasta.name}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(fasta)
    path host_fasta

    output:
    tuple val(meta), path("*.combined.fa"), emit: fasta
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Graft (e.g. human) + host (e.g. mouse) reference for xenograft (PDX) samples. Host contigs
    // are renamed host_<name> so they cannot clash with graft contigs (both use chr1, ...) and
    // are listed after all graft contigs, so HOST_FILTER can drop them from the BAM header.
    def prefix = task.ext.prefix ?: "${meta.id}_${host_fasta.name.replaceAll(/\.(fa|fasta|fna)(\.gz)?$/, '')}"
    def cat_fasta = fasta.name.endsWith('.gz') ? 'zcat' : 'cat'
    def cat_host  = host_fasta.name.endsWith('.gz') ? 'zcat' : 'cat'
    """
    set -o pipefail
    {
        ${cat_fasta} ${fasta}
        ${cat_host} ${host_fasta} | sed 's/^>/>host_/'
    } > ${prefix}.combined.fa
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}_${host_fasta.name.replaceAll(/\.(fa|fasta|fna)(\.gz)?$/, '')}"
    """
    touch ${prefix}.combined.fa
    """
}
