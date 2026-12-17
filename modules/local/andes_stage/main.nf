process ANDES_STAGE {
    tag "${unit.id}"

    container "${params.andes_container ?: ''}"

    cpus { unit.size.threads }
    memory { "${Math.round(unit.size.memory_gb * (1 + 0.5 * (task.attempt - 1)))} GB" }
    errorStrategy 'retry'
    maxRetries 2

    input:
    tuple val(unit), path(cohort_yaml), path(plan_json), val(layout), path(needed, stageAs: 'needed*/*'), path(database), val(sdrf_projects), path(sdrfs, stageAs: 'sdrf_in*/*')

    output:
    tuple val(unit), path({ unit.outputs }, glob: false), emit: outputs

    script:
    def place = placeNeeded(layout)
    def placeSdrfs = Sdrfs.place(sdrf_projects, sdrfs)
    def command = stageCommand(unit, cohort_yaml, plan_json, database, sdrf_projects, task)
    """
    ${place}
    ${placeSdrfs}
    ${command}
    """

    stub:
    def place = placeNeeded(layout)
    def placeSdrfs = Sdrfs.place(sdrf_projects, sdrfs)
    def command = stageCommand(unit, cohort_yaml, plan_json, database, sdrf_projects, task)
    def ready = unit.needs.collect { n -> "test -f '.done/${n}'" }.join('\n    ')
    """
    ${place}
    ${placeSdrfs}
    ${ready}
    ${(sdrf_projects as List).collect { p -> "test -f '${Sdrfs.staged(p as String)}'" }.join('\n    ')}
    cat <<'EOF' > andes.command
    ${command}
    EOF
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

/** The andes cohort stage command of a stage task, on the files it staged. */
def stageCommand(unit, cohort_yaml, plan_json, database, sdrf_projects, task) {
    return [
        'andes cohort stage',
        "--plan ${plan_json}",
        "--config ${cohort_yaml}",
        "--database '${database}'",
        Sdrfs.flags(sdrf_projects as List),
        "--unit '${unit.id}'",
        '--root .',
        "--threads ${task.cpus}",
        "--memory-gb ${task.memory.toGiga()}",
    ].join(' \\\n        ')
}
