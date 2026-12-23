process SITE_INPUTS {
    tag "${entry.group}:${entry.ptm}"
    label 'process_single'

    conda 'bioconda::quantms-utils=0.0.25'
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/quantms-utils:0.0.25--pyh106432d_0' :
        'biocontainers/quantms-utils:0.0.25--pyh106432d_0'}"

    input:
    tuple val(entry), path(psms, stageAs: 'psms*/*'), path(plan_json)

    output:
    tuple val(entry), path('psm/*.psm.parquet', arity: '0..*'), emit: psms

    script:
    """
    site_inputs.py \\
        --psms ${psms} \\
        --plan ${plan_json} \\
        --ptm '${entry.ptm}' \\
        --residues '${entry.residues}' \\
        --runs ${entry.runs.collect { r -> "'${r}'" }.join(' ')} \\
        --out-dir psm
    """

    stub:
    """
    mkdir -p psm
    ${entry.runs.collect { r -> "touch 'psm/${r}.psm.parquet'" }.join('\n    ')}
    """
}
