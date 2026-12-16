//
// Alignment QC: cramino (read / alignment summary, and a sex check from its per-chromosome
// read counts), mosdepth (coverage), a check that the modification tags match the reads, and
// the fraction of each base modification (modkit summary)
//
include { CRAMINO        } from '../../../modules/nf-core/cramino/main'
include { MOSDEPTH       } from '../../../modules/nf-core/mosdepth/main'
include { MODTAG_CHECK   } from '../../../modules/local/modtag_check/main'
include { MODKIT_SUMMARY } from '../../../modules/local/modkit_summary/main'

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

// Sex check from cramino --karyotype: chrX and chrY read density relative to the median autosome.
// Expected: XX ~ X 1.0 / Y 0; XY ~ X 0.5 / Y ~0.3-0.5 (Y is partly unmappable). Tumours and
// cell lines are often aneuploid or have lost chrY, so treat the call as a guide.
// stats: cramino "key -> value" map (karyotype lines are "chromosome -> normalized count").
// Returns [chrX ratio, chrY ratio, call].
def inferSex(Map stats) {
    def autosomes = stats.findAll { key, value -> key ==~ /^(chr)?([1-9]|1[0-9]|2[0-2])$/ && value ==~ /^[0-9.]+$/ }
        .collect { _key, value -> value as double }
        .sort()
    def x_key = ['chrX', 'X'].find { key -> stats.containsKey(key) }
    if (autosomes.size() < 10 || !x_key) {
        return ['NA', 'NA', 'NA (no human autosomes / chrX in the reference)']
    }
    def mid = autosomes.size().intdiv(2)
    def median = autosomes.size() % 2 ? autosomes[mid] : (autosomes[mid - 1] + autosomes[mid]) / 2
    if (median <= 0) {
        return ['NA', 'NA', 'NA (no autosome reads)']
    }
    def y_key = ['chrY', 'Y'].find { key -> stats.containsKey(key) }
    def x = (stats[x_key] as double) / median
    def y = y_key ? (stats[y_key] as double) / median : 0.0
    def call = 'unclear'
    if (x >= 0.75 && y < 0.1) {
        call = 'XX (female)'
    } else if (x >= 0.35 && x < 0.75 && y >= 0.2) {
        call = 'XY (male)'
    } else if (x >= 0.35 && x < 0.75 && y < 0.1) {
        call = 'X0 (male with chrY loss, or female with chrX loss)'
    } else if (x >= 0.75 && y >= 0.2) {
        call = 'unclear (two X with Y reads)'
    }
    return [String.format('%.2f', x), String.format('%.2f', y), call]
}

// modkit summary --tsv ("key<TAB>value") -> [ reads with calls, [ column name: % of calls ] ]
// Keys look like C_pass_frac_modified_m / C_pass_frac_unmodified (pass calls only).
def modkitSummaryColumns(Map stats) {
    def names = [m: '5mC', h: '5hmC', a: '6mA/m6A', '17802': 'pseU', '17596': 'inosine']
    def columns = [:]
    stats.each { key, value ->
        def matcher = key =~ /^([ACGTU])_pass_frac_(modified_(.+)|unmodified)$/
        if (matcher.matches()) {
            def base = matcher.group(1)
            def code = matcher.group(3)
            def name = code ? "${names.get(code, "${base}+${code}")} (%)" : "Unmodified ${base} (%)"
            columns[name.toString()] = String.format('%.1f', (value as double) * 100)
        }
    }
    return [stats.get('total_reads_used', '0'), columns]
}

workflow BAM_QC {

    take:
    ch_bam        // channel: [ meta, bam, bai ]
    skip_cramino  // boolean
    skip_mosdepth // boolean
    skip_modtag_check // boolean
    sex_check     // boolean: add the sex check table (cramino run with --karyotype; DNA only)
    skip_modkit_summary // boolean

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

        if (sex_check) {
            def sex_header = [
                "# id: 'sex_check'",
                "# section_name: 'Sex check'",
                "# description: 'From the per-chromosome read counts of cramino --karyotype: read density of chrX and chrY relative to the median autosome. Expected: female (XX) chrX ~1.0, chrY ~0; male (XY) chrX ~0.5, chrY ~0.3-0.5. Tumours and cell lines are often aneuploid or have lost chrY, so use the call as a guide (e.g. to spot sample swaps).'",
                "# plot_type: 'table'",
                "Sample\tchrX / autosomes\tchrY / autosomes\tInferred sex",
            ].join('\n')
            def ch_sex_table = CRAMINO.out.stats
                .map { meta, txt ->
                    def stats = txt.readLines()
                        .findAll { line -> line.contains('\t') }
                        .collectEntries { line -> def kv = line.split('\t', 2); [(kv[0].trim()): kv[1].trim()] }
                    ([meta.id] + inferSex(stats)).join('\t')
                }
                .collectFile(name: 'sex_check_mqc.tsv', seed: sex_header, newLine: true, sort: true)
            ch_multiqc_files = ch_multiqc_files.mix(ch_sex_table)
        }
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

    if (!skip_modkit_summary) {
        MODKIT_SUMMARY(ch_bam)
        // One table for all samples: the columns depend on the modifications present
        def ch_mods_table = MODKIT_SUMMARY.out.summary
            .map { meta, tsv ->
                def stats = tsv.readLines()
                    .findAll { line -> line.contains('\t') }
                    .collectEntries { line -> def kv = line.split('\t', 2); [(kv[0].trim()): kv[1].trim()] }
                [meta.id] + modkitSummaryColumns(stats)
            }
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map { rows ->
                def mod_columns = rows.collectMany { row -> row[2].keySet() as List }.unique()
                // modified columns first (5mC, 5hmC, ...), unmodified last
                mod_columns = mod_columns.findAll { col -> !col.startsWith('Unmodified') } + mod_columns.findAll { col -> col.startsWith('Unmodified') }
                def lines = [
                    "# id: 'modkit_summary'",
                    "# section_name: 'Modification calls (modkit summary)'",
                    "# description: 'Percentage of passing base-modification calls on a sample of reads (modkit summary). A sample without calls (Reads with calls = 0) was probably basecalled without a modification model.'",
                    "# plot_type: 'table'",
                    (['Sample', 'Reads with calls'] + mod_columns).join('\t'),
                ]
                rows.each { row ->
                    def (id, n_reads, columns) = row
                    lines << ([id, n_reads] + mod_columns.collect { col -> columns.get(col, 'NA') }).join('\t')
                    if ((n_reads as long) == 0) {
                        log.warn("${id}: no base-modification calls found (modkit summary). Was it basecalled with a modification model?")
                    }
                }
                lines.join('\n') + '\n'
            }
            .collectFile(name: 'modkit_summary_mqc.tsv')
        ch_multiqc_files = ch_multiqc_files.mix(ch_mods_table)
    }

    emit:
    multiqc_files = ch_multiqc_files // channel: [ path ]
}
