process PREPARE_READS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(reads, stageAs: "input*/*")
    val keep_tags   // comma-separated SAM tags to keep from the read headers (e.g. "MM,ML,MN"); "*" keeps all

    output:
    tuple val(meta), path("*.reads.fastq.gz"), emit: reads
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Merge all input files of a sample (FASTQ.gz and/or unaligned Dorado BAM) into one FASTQ.gz,
    // keeping only the requested tags in the read headers. Dropping the other Dorado tags avoids a
    // second RG tag in the aligned BAM (minimap2 -y copies header tags, -R adds its own RG) and
    // removes large tags such as the move table (mv).
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def readList = reads instanceof List ? reads : [reads]
    def tags     = keep_tags ?: 'MM,ML,MN'
    def awk_tags = tags.split(',').collect { tag -> tag.trim() }.join('|')
    def commands = readList.collect { f ->
        def name = f.toString()
        if (name.endsWith('.bam')) {
            "samtools fastq --threads ${task.cpus} -T '${tags}' ${name}"
        } else if (tags == '*') {
            "zcat ${name}"
        } else {
            // keep the read name and the requested tags (header fields are tab-separated)
            "zcat ${name} | awk -v FS='\\t' -v OFS='\\t' 'NR % 4 == 1 { h = \$1; for (i = 2; i <= NF; i++) if (\$i ~ /^(${awk_tags}):/) h = h OFS \$i; print h; next } { print }'"
        }
    }
    """
    set -o pipefail
    {
        ${commands.join('\n        ')}
    } | bgzip --threads ${task.cpus} > ${prefix}.reads.fastq.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.reads.fastq.gz
    """
}
