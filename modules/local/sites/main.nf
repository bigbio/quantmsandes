process SITES {
    tag "${entry.group}:${entry.ptm}"
    label 'process_single'

    conda 'bioconda::quantms-utils=0.0.25'
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/quantms-utils:0.0.25--pyh106432d_0' :
        'biocontainers/quantms-utils:0.0.25--pyh106432d_0'}"

    input:
    tuple val(entry), path(onsite, stageAs: 'onsite/*', arity: '0..*'), path(psms, stageAs: 'psms*/*'), path(fasta), path(plan_json)

    output:
    tuple val(entry), path("groups/${entry.group}/sites/${entry.ptm.replace(':', '_')}.tsv"), emit: sites

    script:
    def out = "groups/${entry.group}/sites/${entry.ptm.replace(':', '_')}.tsv"
    """
    mkdir -p "\$(dirname '${out}')"
    sites.py \\
        --onsite ${(onsite instanceof Collection ? onsite : [onsite]).collect { f -> "'${f}'" }.join(' ')} \\
        --psms ${psms} \\
        --fasta ${fasta} \\
        --plan ${plan_json} \\
        --ptm '${entry.ptm}' \\
        --residues '${entry.residues}' \\
        --out '${out}'
    """

    stub:
    def out = "groups/${entry.group}/sites/${entry.ptm.replace(':', '_')}.tsv"
    """
    mkdir -p "\$(dirname '${out}')"
    printf 'protein\\tresidue\\tposition\\tpsms\\tstudies\\n' > '${out}'
    """
}
