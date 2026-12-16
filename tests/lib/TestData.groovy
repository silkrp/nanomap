import java.nio.file.Files
import java.nio.file.Paths

/*
 * Helpers for the nf-test pipeline tests.
 */
class TestData {

    // The test samplesheets (tests/data/samplesheet*.csv) give paths relative to the pipeline
    // directory (tests/data/...), as when the pipeline is launched from there. nf-test launches
    // it from its own directory, so link tests/data into that directory, the same way, and
    // return the path of the samplesheet.
    static String samplesheet(String name, String baseDir, String launchDir) {
        def link = Paths.get(launchDir, 'tests', 'data')
        if (!Files.exists(link)) {
            Files.createDirectories(link.parent)
            Files.createSymbolicLink(link, Paths.get(baseDir, 'tests', 'data'))
        }
        return "${baseDir}/tests/data/${name}"
    }

    // A QC table with a header line and one row per sample, as a list of maps column -> value.
    static List<Map> tsv(String path) {
        def lines = new File(path).readLines().findAll { it.trim() }
        def header = lines[0].split('\t', -1) as List
        return lines.drop(1).collect { line -> [header, line.split('\t', -1) as List].transpose().collectEntries() }
    }

    // cramino report without the lines that change between runs (creation time).
    static List<String> cramino(String path) {
        return new File(path).readLines().findAll { it.trim() && !it.startsWith('Creation time') }
    }

    // modkit summary (key<TAB>value). The call counts vary a little between runs (modkit
    // estimates the pass threshold from a random sample of calls), so keep only the stable
    // fields: modified bases and the number of reads used.
    static Map modkitSummary(String path) {
        def all = new File(path).readLines().findAll { it.trim() }.collectEntries { line ->
            def f = line.split('\t', -1)
            [(f[0]): f.size() > 1 ? f[1] : '']
        }
        return all.findAll { k, v -> k == 'mod_bases' || k.startsWith('count_reads_') || k == 'total_reads_used' }
    }

    // fraction of pass calls that are modified with the given code (e.g. C, m), from a modkit summary
    static double modkitFraction(String path, String base, String code) {
        def line = new File(path).readLines().find { it.startsWith("${base}_pass_frac_modified_${code}\t") }
        return line ? line.split('\t')[1] as double : -1
    }
}
