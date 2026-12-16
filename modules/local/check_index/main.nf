process CHECK_INDEX {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/40/40a39951375e148d401c77e200777053cb628a4095bda598f7d41db08cbbfa4c/data'
        : 'community.wave.seqera.io/library/minimap2:2.30--dde6b0c5fbc82ebd'}"

    input:
    tuple val(meta), path(index)
    val host_expected   // true with --host_fasta: the index must be the combined reference + host one

    output:
    tuple val(meta), path(index, includeInputs: true), emit: index
    tuple val("${task.process}"), val('minimap2'), eval("minimap2 --version"), emit: versions_minimap2, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Guard for a prebuilt --minimap2_index, run once before any alignment: the index must contain
    // the host contigs (host_*, from COMBINE_REFERENCE) with --host_fasta, and none without it.
    // minimap2 prints the @SQ header lines of the index without aligning anything (no reads).
    def want_host = host_expected ? 'true' : 'false'
    """
    touch no_reads.fq
    if ! minimap2 -a ${index} no_reads.fq > header.sam 2> minimap2.log; then
        cat minimap2.log >&2
        echo "ERROR: could not read the minimap2 index ${index}." >&2
        exit 1
    fi
    n_contigs=\$(grep -c '^@SQ' header.sam || true)
    n_host=\$(grep -c \$'^@SQ\\tSN:host_' header.sam || true)
    echo "${index}: \${n_contigs} sequences, \${n_host} host_* sequences"

    if [ "\${n_contigs}" -eq 0 ]; then
        echo "ERROR: no sequences found in the minimap2 index ${index}." >&2
        exit 1
    fi
    if [ "${want_host}" = "true" ] && [ "\${n_host}" -eq 0 ]; then
        echo "ERROR: --host_fasta is set, but --minimap2_index (${index}) has no host_* contigs: it is an index of the reference alone, so no host reads would be removed." >&2
        echo "Use the combined index saved by a --host_fasta run with --save_reference (reference/<fasta>_<host>.combined.mmi), or leave out --minimap2_index to build it." >&2
        exit 1
    fi
    if [ "${want_host}" = "false" ] && [ "\${n_host}" -gt 0 ]; then
        echo "ERROR: --minimap2_index (${index}) is a combined reference + host index (\${n_host} host_* contigs), but --host_fasta is not set, so host reads would be kept." >&2
        echo "Add --host_fasta (the same host genome) to remove the host reads, or use an index of the reference alone." >&2
        exit 1
    fi
    rm -f header.sam no_reads.fq
    """

    stub:
    """
    """
}
