import groovy.json.JsonSlurper
import java.nio.file.Path

/**
 * Reads the units and runs of an andes cohort plan (plan.json).
 * Only the fields the pipeline needs to schedule tasks are returned; the
 * command-line arguments of a unit or a run are never read here.
 */
class Plan {

    static final List<String> KEYS = ['id', 'kind', 'group', 'run', 'needs', 'outputs', 'size']

    static List<Map> units(Path planJson) {
        def plan = new JsonSlurper().parse(planJson.toFile())
        if (!(plan instanceof Map) || !(plan.units instanceof List)) {
            throw new IllegalArgumentException("${planJson}: no 'units' list in plan")
        }
        return plan.units.collect { unit ->
            KEYS.collectEntries { key -> [(key): unit[key]] }
        }
    }

    /**
     * Fails when a group of the plan has no finalize unit: its kind (dda: protein inference,
     * xl: crosslink FDR) writes no QPX tables, which the pipeline publishes and localizes from.
     */
    static void checkGroups(Path planJson) {
        def plan = new JsonSlurper().parse(planJson.toFile())
        if (!(plan instanceof Map) || !(plan.groups instanceof List) || !(plan.units instanceof List)) {
            throw new IllegalArgumentException("${planJson}: no 'groups' or 'units' list in plan")
        }
        def finalized = plan.units.findAll { u -> u.kind?.toString()?.endsWith('finalize') }.collect { u -> u.group } as Set
        def unsupported = plan.groups.findAll { g -> !finalized.contains(g.name) }
        if (unsupported) {
            def list = unsupported.collect { g -> "${g.name} (kind ${g.kind})" }.join(', ')
            throw new IllegalArgumentException(
                "${planJson}: group(s) ${list} have no QPX finalize; cohort mode in the pipeline supports " +
                "LFQ and TMT groups (and labelled groups, finalized as LFQ). Exclude those projects, or analyse " +
                "them with andes cohort run")
        }
    }

    /** The id, group and raw file of each run of the plan. */
    static List<Map> runs(Path planJson) {
        def plan = new JsonSlurper().parse(planJson.toFile())
        if (!(plan instanceof Map) || !(plan.runs instanceof List)) {
            throw new IllegalArgumentException("${planJson}: no 'runs' list in plan")
        }
        return plan.runs.collect { run -> [run: run.run, group: run.group, file: run.file] }
    }
}
