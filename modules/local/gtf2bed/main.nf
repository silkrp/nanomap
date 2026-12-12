process GTF2BED {
    tag "${gtf.name}"
    label 'process_single'

    // paftools.js ships with minimap2 (same container as MINIMAP2_ALIGN)
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/37/37671219cfd244eb9b33db9345d3543ffd83037419a1c57f4648aace493ec2c2/data'
        : 'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce'}"

    input:
    path gtf

    output:
    path "*.junctions.bed", emit: bed
    tuple val("${task.process}"), val('minimap2'), eval("minimap2 --version"), emit: versions_minimap2, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // BED12 of annotated transcripts, for minimap2 --junc-bed (spliced alignment)
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    def unzip = gtf.name.endsWith('.gz') ? "zcat ${gtf} > annotation.gtf" : "ln -s ${gtf} annotation.gtf"
    """
    ${unzip}
    paftools.js gff2bed annotation.gtf > ${prefix}.junctions.bed
    """

    stub:
    def prefix = task.ext.prefix ?: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '')
    """
    touch ${prefix}.junctions.bed
    """
}
