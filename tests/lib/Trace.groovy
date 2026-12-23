/**
 * The tasks of a test's trace file (meta/trace.csv, written with the fields of
 * tests/cohort.config): process name, tag, status, submit and complete in ms, and work folder.
 */
class Trace {

    static List<Map> tasks(String launchDir) {
        def lines = new File("${launchDir}/meta/trace.csv").readLines()
        def header = lines[0].split('\t') as List
        return lines.drop(1).collect { l ->
            def t = [header, l.split('\t') as List].transpose().collectEntries()
            def m = (t.name =~ /^(?:.*:)?([A-Z0-9_]+) \((.*)\)$/)
            def (hashDir, hashPrefix) = t.hash.tokenize('/')
            [
                process: m[0][1],
                tag: m[0][2],
                status: t.status,
                submit: t.submit as long,
                complete: (t.complete ?: '0') as long,
                dir: new File("${launchDir}/work/${hashDir}").listFiles().find { d -> d.name.startsWith(hashPrefix) },
            ]
        }
    }
}
