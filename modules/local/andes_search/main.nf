process ANDES_SEARCH {
    tag "${unit.id}"

    container "${params.andes_container ?: ''}"

    cpus { unit.size.threads }
    memory { "${Math.round(unit.size.memory_gb * (1 + 0.5 * (task.attempt - 1)))} GB" }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
    tuple val(unit), path(spectrum, stageAs: 'spectrum/*'), path(cohort_yaml), path(plan_json), path(database)

    output:
    tuple val(unit), path({ unit.outputs }, glob: false), emit: outputs

    script:
    def command = searchCommand(unit, spectrum, cohort_yaml, plan_json, database, task.cpus)
    """
    ${command}
    """

    stub:
    def command = searchCommand(unit, spectrum, cohort_yaml, plan_json, database, task.cpus)
    """
    cat <<'EOF' > andes.command
    ${command}
    EOF
    ${unit.outputs.collect { o -> "mkdir -p \"\$(dirname '${o}')\" && echo '${unit.id}' > '${o}'" }.join('\n    ')}
    """
}

/** The andes cohort search command of a search task, on the files it staged. */
def searchCommand(unit, spectrum, cohort_yaml, plan_json, database, cpus) {
    return [
        'andes cohort search',
        "--plan ${plan_json}",
        "--config ${cohort_yaml}",
        "--spectrum '${spectrum}'",
        "--database '${database}'",
        "--run '${unit.run}'",
        '--root .',
        "--threads ${cpus}",
    ].join(' \\\n        ')
}
