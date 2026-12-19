include { searchCommand } from '../andes_search/main'

process ANDES_SEARCH_MANY {
    tag "${units.collect { u -> u.id }.join(',')}"

    container "${params.andes_container ?: ''}"

    cpus { units.sum { u -> threadsPerRun(u) } }
    memory { "${Math.round(units.sum { u -> memoryPerRun(u) } * (1 + 0.5 * (task.attempt - 1)))} GB" }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
    tuple val(units), path(spectra, stageAs: 'spectrum/*/*', arity: '1..*'), path(cohort_yaml), path(plan_json), path(database)

    output:
    // Only the outputs of the runs that succeeded; failed.txt lists the others.
    tuple val(units), path('failed.txt'), path({ units.collectMany { u -> u.outputs } }, glob: false, arity: '0..*'), emit: searched

    script:
    def bodies = units.withIndex().collect { u, i ->
        searchCommand(u, spectra[i], cohort_yaml, plan_json, database, runThreads(u, units, task.cpus))
    }
    """
    ${searchAll(units, bodies)}
    """

    stub:
    def fail = task.ext.fail_runs ?: []
    def bodies = units.withIndex().collect { u, i ->
        def command = searchCommand(u, spectra[i], cohort_yaml, plan_json, database, runThreads(u, units, task.cpus))
        [
            "mkdir -p commands && cat <<'EOF' > 'commands/${u.run}.command'",
            command,
            'EOF',
        ] + (fail.contains(u.run) ? ['exit 1'] : u.outputs.collect { o ->
            "mkdir -p \"\$(dirname '${o}')\" && echo '${u.id}' > '${o}'"
        })
    }.collect { lines -> lines.join('\n') }
    """
    ${searchAll(units, bodies)}
    """
}

/** The threads of each search of a unit: --search_threads_per_run, else the plan's. */
def threadsPerRun(unit) {
    return params.search_threads_per_run ? (params.search_threads_per_run as int) : unit.size.threads
}

/**
 * The --threads of one search in a task of `cpus` cpus: its own threads, scaled down in
 * proportion when a cpu cap (resourceLimits) gave the task fewer cpus than its runs ask for.
 */
def runThreads(unit, units, cpus) {
    def asked = units.sum { u -> threadsPerRun(u) }
    def own = threadsPerRun(unit)
    return cpus >= asked ? own : Math.max(1, Math.floor(own * cpus / asked) as int)
}

/** The memory (GB) of each search of a unit: --search_memory_gb_per_run, else the plan's. */
def memoryPerRun(unit) {
    return params.search_memory_gb_per_run ? (params.search_memory_gb_per_run as int) : unit.size.memory_gb
}

/**
 * A bash script that runs `bodies[i]`, the search of `units[i]`, all at once, each with its
 * own log in logs/. A search that exits non-zero or misses an output is listed in failed.txt;
 * the script itself always exits 0, so one bad run does not fail the others.
 */
def searchAll(units, bodies) {
    def start = units.withIndex().collect { u, i ->
        "(\n${bodies[i]}\n) > 'logs/${u.run}.log' 2>&1 &\npid_${i}=\$!"
    }
    def check = units.withIndex().collect { u, i ->
        def exists = u.outputs.collect { o -> "[ -e '${o}' ]" }.join(' && ')
        [
            "if wait \$pid_${i} && ${exists}; then",
            "    :",
            'else',
            "    echo '${u.run}' >> failed.txt",
            "    echo 'search of ${u.run} failed; last lines of logs/${u.run}.log:' >&2",
            "    tail -n 20 'logs/${u.run}.log' >&2",
            'fi',
        ].join('\n')
    }
    return (['mkdir -p logs', ': > failed.txt'] + start + check).join('\n')
}
