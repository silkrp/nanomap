//
// Alignment QC: cramino (read / alignment summary) and mosdepth (coverage)
//
include { CRAMINO  } from '../../../modules/nf-core/cramino/main'
include { MOSDEPTH } from '../../../modules/nf-core/mosdepth/main'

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

    emit:
    multiqc_files = ch_multiqc_files // channel: [ path ]
}
