process HOST_FILTER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(bam, stageAs: 'combined/*'), path(bai, stageAs: 'combined/*')

    output:
    tuple val(meta), path("${prefix}.bam"), path("${prefix}.bam.bai"), emit: bam
    tuple val(meta), path("*.host_filter.tsv")                         , emit: stats
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Remove host (e.g. mouse) reads from an alignment to the combined graft + host reference
    // (host contigs named host_*):
    //  - reads whose primary alignment is on a host contig: all their records are removed
    //  - graft reads' supplementary records on host contigs are removed, and host entries are
    //    removed from SA tags
    //  - host contigs are removed from the header
    // The result looks like an alignment to the graft reference alone.
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -o pipefail

    # guard: the BAM must come from the combined reference (host contigs named host_*)
    if ! samtools view -H ${bam} | grep -q \$'^@SQ\\tSN:host_'; then
        echo "ERROR: ${bam.name} has no host_* contigs, so it was not aligned to the combined reference + host genome." >&2
        echo "With --host_fasta and --minimap2_index, the index must be the combined one saved by a --host_fasta --save_reference run (reference/*.combined.mmi)." >&2
        exit 1
    fi

    # reads whose primary alignment is on the host
    samtools view --threads ${task.cpus} -F 0x904 ${bam} \\
        | awk -v FS='\\t' '\$3 ~ /^host_/ { print \$1 }' > host_reads.txt

    samtools view -h --threads ${task.cpus} ${bam} \\
        | awk -v FS='\\t' -v OFS='\\t' -v hostfile=host_reads.txt '
            BEGIN { while ((getline name < hostfile) > 0) host[name] = 1 }
            /^@SQ/ { if (\$2 ~ /^SN:host_/) next; print; next }
            /^@/   { print; next }
            (\$1 in host) { next }
            \$3 ~ /^host_/ { supp_removed++; next }
            {
                line = \$1
                for (i = 2; i <= NF; i++) {
                    f = \$i
                    if (f ~ /^SA:Z:/ && f ~ /host_/) {
                        n = split(substr(f, 6), sa, ";"); kept = ""
                        for (j = 1; j <= n; j++) if (sa[j] != "" && sa[j] !~ /^host_/) kept = kept sa[j] ";"
                        if (kept == "") continue
                        f = "SA:Z:" kept
                    }
                    line = line OFS f
                }
                print line
            }
            END { print supp_removed + 0 > "supplementary_removed.txt" }' \\
        | samtools view --threads ${task.cpus} -b -o ${prefix}.bam##idx##${prefix}.bam.bai --write-index -

    primary=\$(samtools view -c -F 0x904 ${bam})
    host=\$(wc -l < host_reads.txt)
    pct=\$(awk -v h=\$host -v p=\$primary 'BEGIN { printf "%.2f", (p > 0 ? 100 * h / p : 0) }')
    printf "sample\\tmapped_primary_reads\\thost_reads_removed\\thost_percent\\tgraft_supplementary_on_host_removed\\n" > ${prefix}.host_filter.tsv
    printf "${meta.id}\\t%s\\t%s\\t%s\\t%s\\n" \$primary \$host \$pct \$(cat supplementary_removed.txt) >> ${prefix}.host_filter.tsv
    rm host_reads.txt supplementary_removed.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bam ${prefix}.bam.bai
    printf "sample\\tmapped_primary_reads\\thost_reads_removed\\thost_percent\\tgraft_supplementary_on_host_removed\\n" > ${prefix}.host_filter.tsv
    """
}
