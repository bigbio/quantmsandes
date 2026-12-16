import groovy.json.JsonSlurper
import java.nio.file.Path

/**
 * Reads the units of an andes cohort plan (plan.json).
 * Only the fields the pipeline needs to schedule tasks are returned; the
 * command-line arguments of a unit are never read here.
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
}
