import java.nio.file.Path

/**
 * The SDRFs of the pipeline's --input, by project, read as bin/cohort_config.py reads them:
 * one SDRF (a cohort of one project, named after the file), or a project<TAB>sdrf listing
 * whose relative paths are relative to the listing's folder. Each task stages them as
 * sdrf/<project>.sdrf.tsv.
 */
class Sdrfs {

    /** [projects, files] of `input`, in input order. */
    static List read(Path input) {
        if (isSdrf(input)) {
            def name = project(input)
            check(input, [name])
            return [[name], [input]]
        }
        def projects = []
        def files = []
        input.readLines().eachWithIndex { raw, i ->
            def line = raw.replaceAll(/\r$/, '')
            if (!line.trim()) {
                return
            }
            def cols = line.split('\t', -1) as List
            if (cols.size() < 2 || !cols[0].trim() || !cols[1].trim()) {
                throw new IllegalArgumentException("${input}:${i + 1}: expected 'project<TAB>sdrf'")
            }
            def (name, sdrf) = [cols[0].trim(), cols[1].trim()]
            if (i == 0 && name == 'project' && sdrf == 'sdrf') {
                return
            }
            projects << name
            files << input.parent.resolve(sdrf)
        }
        if (!projects) {
            throw new IllegalArgumentException("${input}: no projects listed")
        }
        check(input, projects)
        return [projects, files]
    }

    /**
     * Fails, naming them, on project names that cannot name a staged SDRF or a
     * PROJECT=SDRF flag (empty, or holding `'`, `/` or `=`) and on projects listed twice.
     */
    static void check(Path input, List projects) {
        def bad = projects.findAll { p -> !p || p =~ /['\/=]/ }
        if (bad) {
            throw new IllegalArgumentException(
                "${input}: project names may not be empty or contain ', / or =: ${bad.collect { p -> "'${p}'" }.join(', ')}")
        }
        def twice = projects.countBy { p -> p }.findAll { _p, n -> n > 1 }.keySet()
        if (twice) {
            throw new IllegalArgumentException("${input}: projects listed twice: ${twice.join(', ')}")
        }
    }

    /** An SDRF is named *.sdrf[.tsv] or starts with the 'source name' column. */
    static boolean isSdrf(Path path) {
        if (path.fileName.toString().contains('.sdrf')) {
            return true
        }
        def first = path.withReader { r -> r.readLine() } ?: ''
        return first.split('\t')[0].trim().toLowerCase() == 'source name'
    }

    /** The project of a single SDRF: its file name without .tsv/.txt/.csv and .sdrf. */
    static String project(Path path) {
        def name = path.fileName.toString()
        for (ext in ['.tsv', '.txt', '.csv']) {
            if (name.endsWith(ext)) {
                name = name[0..<(name.length() - ext.length())]
            }
        }
        if (name.endsWith('.sdrf')) {
            name = name[0..<(name.length() - '.sdrf'.length())]
        }
        return name
    }

    /** The staged name of a project's SDRF in a task folder. */
    static String staged(String project) {
        return "sdrf/${project}.sdrf.tsv"
    }

    /**
     * Shell lines that move each SDRF a task staged under `sdrf_in*` (`files`, the task's
     * path input) to sdrf/<project>.sdrf.tsv, in the order of `projects`.
     */
    static String place(List projects, files) {
        def list = files instanceof List ? files : [files]
        if (list.size() != projects.size()) {
            throw new IllegalArgumentException("${projects.size()} projects but ${list.size()} SDRF files")
        }
        def lines = ['mkdir -p sdrf']
        [projects, list].transpose().each { p, f -> lines << "mv '${f}' '${staged(p as String)}'".toString() }
        lines << 'rmdir sdrf_in*'
        return lines.join('\n    ')
    }

    /** The --sdrf flags of andes cohort stage, one per project. */
    static String flags(List projects) {
        return projects.collect { p -> "--sdrf '${p}=${staged(p as String)}'" }.join(' ')
    }
}
