process RESCUE_UNREPAIRED {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(trimmed), path(repaired)

    output:
    tuple val(meta), path("${prefix}.bam"), emit: bam
    tuple val(meta), path("*.modtag_repair.tsv"), emit: stats
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // modkit repair drops every read it cannot repair (no MM/ML in the donor, or an ambiguous match
    // of the trimmed read to the untrimmed one). Add those reads back from the trimmed BAM with
    // their stale MM/ML/MN tags removed, so no reads are lost and no read carries wrong tags.
    prefix = task.ext.prefix ?: "${meta.id}"
    if ("${trimmed}" == "${prefix}.bam" || "${repaired}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    set -o pipefail
    samtools view ${repaired} | cut -f1 > repaired_names.txt
    samtools view -b -N ^repaired_names.txt -x MM -x ML -x MN -o unrepaired.bam ${trimmed}
    samtools cat -o ${prefix}.bam ${repaired} unrepaired.bam

    total=\$(samtools view -c ${trimmed})
    repaired=\$(wc -l < repaired_names.txt)
    rescued=\$(samtools view -c unrepaired.bam)
    printf "sample\\treads\\trepaired\\tunrepaired_tags_removed\\n${meta.id}\\t%s\\t%s\\t%s\\n" \$total \$repaired \$rescued > ${prefix}.modtag_repair.tsv
    rm unrepaired.bam repaired_names.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bam
    printf "sample\\treads\\trepaired\\tunrepaired_tags_removed\\n" > ${prefix}.modtag_repair.tsv
    """
}
