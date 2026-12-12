process MODTAG_CHECK {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.modtag_check.tsv"), emit: stats
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Check that the MM/ML tags still describe the stored sequence: MN (the read length the
    // modification calls were made on) must equal the length of SEQ. Checks the first
    // n_records primary and supplementary records (reading the whole BAM is not needed).
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def n_records = task.ext.args ?: 100000
    """
    # head closes the pipe early; samtools then exits on SIGPIPE, which is expected
    set +o pipefail

    count() {
        awk -v FS='\\t' '{
            n++
            for (i = 12; i <= NF; i++) if (\$i ~ /^MN:i:/) {
                mods++
                if (substr(\$i, 6) + 0 != length(\$10)) bad++
            }
        } END { printf "%d\\t%d\\t%d", n, mods, bad }'
    }
    primary=\$(samtools view -F 0x900 ${bam} | head -n ${n_records} | count)
    supplementary=\$(samtools view -f 0x800 ${bam} | head -n ${n_records} | count)

    printf "sample\\tprimary_checked\\tprimary_with_MN\\tprimary_MN_mismatch\\tsupplementary_checked\\tsupplementary_with_MN\\tsupplementary_MN_mismatch\\n" > ${prefix}.modtag_check.tsv
    printf "${meta.id}\\t%s\\t%s\\n" "\$primary" "\$supplementary" >> ${prefix}.modtag_check.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf "sample\\tprimary_checked\\tprimary_with_MN\\tprimary_MN_mismatch\\tsupplementary_checked\\tsupplementary_with_MN\\tsupplementary_MN_mismatch\\n" > ${prefix}.modtag_check.tsv
    """
}
