process ANDES_STAGE {
    tag "${unit.id}"

    container "${params.andes_container ?: ''}"

    cpus { unit.size.threads }
    memory { "${Math.round(unit.size.memory_gb * (1 + 0.5 * (task.attempt - 1)))} GB" }
    errorStrategy 'retry'
    maxRetries 2

    input:
    tuple val(unit), path(cohort_yaml), path(plan_json), val(layout), path(needed, stageAs: 'needed*/*')

    output:
    tuple val(unit), path({ unit.outputs }, glob: false), emit: outputs

    script:
    def place = placeNeeded(layout)
    """
    ${place}
    andes cohort stage \\
        --plan ${plan_json} \\
        --config ${cohort_yaml} \\
        --unit '${unit.id}' \\
        --root . \\
        --threads ${task.cpus} \\
        --memory-gb ${task.memory.toGiga()}
    """

    stub:
    def place = placeNeeded(layout)
    def ready = unit.needs.collect { n -> "test -f '.done/${n}'" }.join('\n    ')
    """
    ${place}
    ${ready}
    ${unit.outputs.collect { o -> "mkdir -p \"\$(dirname '${o}')\" && echo '${unit.id}' > '${o}'" }.join('\n    ')}
    """
}

/**
 * Shell lines that move each staged file `needed<i>/<name>` to its path in the plan's
 * relative layout, `layout[i - 1]`, then remove the emptied staging folders.
 */
def placeNeeded(List<String> layout) {
    return layout.withIndex().collect { rel, i ->
        "mkdir -p \"\$(dirname '${rel}')\" && mv 'needed${i + 1}/${rel.tokenize('/')[-1]}' '${rel}'"
    }.plus('rmdir needed*').join('\n    ')
}
