//
// Alignment QC: cramino (read / alignment summary), mosdepth (coverage) and a check that the
// modification tags match the aligned reads
//
include { CRAMINO      } from '../../../modules/nf-core/cramino/main'
include { MOSDEPTH     } from '../../../modules/nf-core/mosdepth/main'
include { MODTAG_CHECK } from '../../../modules/local/modtag_check/main'

// cramino text output keys (one "key<TAB>value" per line) -> MultiQC column names
def craminoColumns() {
    return [
        'Number of reads'    : 'Reads',
        'Yield [Gb]'         : 'Yield (Gb)',
        'Yield [Gb] (>25kb)' : 'Yield >25kb (Gb)',
        'Mean coverage'      : 'Mean coverage',
        'N50'                : 'Read N50',
        'Median length'      : 'Median read length',
        'N50 aligned'        : 'Aligned N50',
        'Median identity'    : 'Median identity (%)',
    ]
}

workflow BAM_QC {

    take:
    ch_bam        // channel: [ meta, bam, bai ]
    skip_cramino  // boolean
    skip_mosdepth // boolean
    skip_modtag_check // boolean

    main:
    def ch_multiqc_files = channel.empty()

    if (!skip_cramino) {
        CRAMINO(ch_bam)
        // one MultiQC table with a row per sample
        def columns = craminoColumns()
        def header = [
            "# id: 'cramino'",
            "# section_name: 'Alignment summary (cramino)'",
            "# description: 'Read and alignment metrics from cramino (primary alignments). Yield and coverage use the aligned read length.'",
            "# plot_type: 'table'",
            (['Sample'] + columns.values()).join('\t'),
        ].join('\n')
        def ch_cramino_table = CRAMINO.out.stats
            .map { meta, txt ->
                def stats = txt.readLines()
                    .findAll { line -> line.contains('\t') }
                    .collectEntries { line -> def kv = line.split('\t', 2); [(kv[0].trim()): kv[1].trim()] }
                ([meta.id] + columns.keySet().collect { key -> stats.get(key, 'NA') }).join('\t')
            }
            .collectFile(name: 'cramino_mqc.tsv', seed: header, newLine: true, sort: true)
        ch_multiqc_files = ch_multiqc_files.mix(ch_cramino_table)
    }

    if (!skip_mosdepth) {
        MOSDEPTH(ch_bam.map { meta, bam, bai -> [meta, bam, bai, []] }, [[:], []], [])
        ch_multiqc_files = ch_multiqc_files
            .mix(MOSDEPTH.out.global_txt.map { _meta, txt -> txt })
            .mix(MOSDEPTH.out.summary_txt.map { _meta, txt -> txt })
    }

    if (!skip_modtag_check) {
        MODTAG_CHECK(ch_bam)
        def check_header = [
            "# id: 'modtag_check'",
            "# section_name: 'Modification tag check'",
            "# description: 'MM/ML/MN tags of the aligned reads (first 100,000 primary and supplementary records). MN mismatch: records whose MN tag (read length the modification calls were made on) differs from the stored sequence length; should be 0.'",
            "# plot_type: 'table'",
            "Sample\tPrimary checked\tPrimary with MN\tPrimary MN mismatch\tSupplementary checked\tSupplementary with MN\tSupplementary MN mismatch",
        ].join('\n')
        def ch_check_rows = MODTAG_CHECK.out.stats.map { _meta, tsv -> tsv.readLines()[1] }
        // warn in the log too: a mismatch means the methylation calls do not line up with the reads
        ch_check_rows.subscribe { row ->
            def f = row.split('\t')
            if ((f[3] as long) > 0 || (f[6] as long) > 0) {
                log.warn("${f[0]}: MM/ML/MN tags do not match the read sequence (MN mismatch: ${f[3]} primary, ${f[6]} supplementary records). Methylation calls from this BAM are unreliable.")
            }
        }
        ch_multiqc_files = ch_multiqc_files.mix(
            ch_check_rows.collectFile(name: 'modtag_check_mqc.tsv', seed: check_header, newLine: true, sort: true)
        )
    }

    emit:
    multiqc_files = ch_multiqc_files // channel: [ path ]
}
