process GTF2BED {
    tag "${gtf.name}"
    label 'process_single'

    // awk, sort and gzip only: reuses the minimap2 container (already pulled for MINIMAP2_ALIGN)
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/37/37671219cfd244eb9b33db9345d3543ffd83037419a1c57f4648aace493ec2c2/data'
        : 'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce'}"

    input:
    path gtf

    output:
    path "*.junctions.bed", emit: bed

    when:
    task.ext.when == null || task.ext.when

    script:
    // BED12 of annotated transcripts (exon blocks only), for minimap2 --junc-bed (spliced alignment).
    // Not paftools.js gff2bed: it groups exons only while consecutive lines share a transcript_id,
    // so position-sorted GTFs (e.g. iGenomes NCBI genes.gtf) split overlapping transcripts and it
    // fails with "inconsistent thick start or end". Here exons are grouped by transcript_id,
    // chromosome and strand wherever they are in the file (RefSeq reuses IDs on chrX/chrY), and CDS
    // lines are ignored: minimap2 only uses the blocks, so thickStart/thickEnd span the transcript.
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    """
    set -o pipefail
    gzip -cdf ${gtf} \\
        | awk -F '\\t' -v OFS='\\t' '
            \$3 == "exon" && match(\$9, /transcript_id "[^"]+"/) {
                id = substr(\$9, RSTART + 15, RLENGTH - 16)
                k = id SUBSEP \$1 SUBSEP \$7
                n[k]++
                s[k, n[k]] = \$4 - 1
                e[k, n[k]] = \$5
            }
            END {
                for (k in n) {
                    split(k, a, SUBSEP)
                    m = n[k]
                    for (i = 2; i <= m; i++) {          # insertion sort of the exons by start
                        ts = s[k, i]; te = e[k, i]
                        for (j = i - 1; j >= 1 && s[k, j] > ts; j--) { s[k, j + 1] = s[k, j]; e[k, j + 1] = e[k, j] }
                        s[k, j + 1] = ts; e[k, j + 1] = te
                    }
                    st = s[k, 1]; en = 0; sizes = ""; starts = ""
                    for (i = 1; i <= m; i++) {
                        if (e[k, i] > en) en = e[k, i]
                        sizes = sizes (e[k, i] - s[k, i]) ","
                        starts = starts (s[k, i] - st) ","
                    }
                    print a[2], st, en, a[1], 1000, a[3], st, en, "196,196,196", m, sizes, starts
                }
            }' \\
        | sort -k1,1 -k2,2n -k4,4 > ${prefix}.junctions.bed
    """

    stub:
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    """
    touch ${prefix}.junctions.bed
    """
}
