process COHORT_PLAN {
    tag "${config.simpleName}"
    label 'process_single'

    container "${params.andes_container ?: ''}"

    input:
    path config

    output:
    path "plan.json", emit: plan

    script:
    """
    andes cohort plan ${config} --output plan.json
    """

    stub:
    def units = [
        unit('search:stub', 'search', 'stub', [], ['runs/stub/stub.pin'] + ['ms1', 'ms2', 'quant'].collect { t -> "groups/lfq/quant/stub.${t}.parquet".toString() }),
        unit('rescore:lfq', 'rescore', null, ['search:stub'], ['target.psms.txt', 'decoy.psms.txt', 'weights.txt'].collect { t -> "groups/lfq/lfq.${t}".toString() }),
        unit('library:lfq', 'library', null, ['rescore:lfq'], ['groups/lfq/quant/library.parquet', 'groups/lfq/quant/alignment.parquet']),
        unit('extract:lfq:stub', 'extract', 'stub', ['library:lfq'], ['groups/lfq/quant/stub.extract.parquet']),
        unit('lfq-finalize:lfq', 'lfq-finalize', null, ['extract:lfq:stub'], ['groups/lfq/qpx/quantms.feature.parquet', 'groups/lfq/qpx/quantms.pg.parquet']),
    ]
    def runs = [
        [run: 'stub', project: 'stub', file: "${params.root_folder}/stub.raw".toString(), stage_as: 'stub.raw', kind: 'lfq', group: 'lfq',
         args: ['--fixed-mods', 'Carbamidomethyl (C)', '--variable-mods', 'Oxidation (M), Phospho (STY)', '--lfq'],
         mods: [fixed: ['Carbamidomethyl (C)'], variable: ['Oxidation (M)', 'Phospho (STY)']]],
    ]
    def groups = [[name: 'lfq', kind: 'lfq', dir: 'groups/lfq']]
    """
    cat <<'EOF' > plan.json
    ${groovy.json.JsonOutput.toJson([runs: runs, groups: groups, units: units])}
    EOF
    """
}

/**
 * A unit of the one-run LFQ phospho plan the stub writes, with its marker after `outputs`.
 */
def unit(String id, String kind, String run, List needs, List outputs) {
    return [id: id, kind: kind, group: 'lfq', run: run, needs: needs, outputs: outputs + [".done/${id}".toString()], size: [threads: 1, memory_gb: 1]]
}
