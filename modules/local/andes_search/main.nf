process ANDES_SEARCH {
    tag "${unit.id}"

    container "${params.andes_container ?: ''}"

    cpus { unit.size.threads }
    memory { "${Math.round(unit.size.memory_gb * (1 + 0.5 * (task.attempt - 1)))} GB" }
    errorStrategy { task.attempt <= 2 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
    tuple val(unit), path(spectrum, stageAs: 'spectrum/*'), path(cohort_yaml), path(plan_json)

    output:
    tuple val(unit), path({ unit.outputs }, glob: false), emit: outputs

    script:
    """
    andes cohort search \\
        --plan ${plan_json} \\
        --config ${cohort_yaml} \\
        --spectrum '${spectrum}' \\
        --run '${unit.run}' \\
        --root . \\
        --threads ${task.cpus}
    """

    stub:
    """
    ${unit.outputs.collect { o -> "mkdir -p \"\$(dirname '${o}')\" && echo '${unit.id}' > '${o}'" }.join('\n    ')}
    """
}
