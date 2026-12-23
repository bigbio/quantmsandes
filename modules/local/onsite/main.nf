process ONSITE {
    tag "${meta.run}:${meta.ptm}"
    label 'process_medium'

    container "${params.onsite_container ?: ''}"

    input:
    tuple val(meta), path(psm), path(mzml)

    output:
    tuple val(meta), path("groups/${meta.group}/onsite/${meta.run}.${meta.ptm.replace(':', '_')}.psm.parquet"), emit: psms

    script:
    def out = "groups/${meta.group}/onsite/${meta.run}.${meta.ptm.replace(':', '_')}.psm.parquet"
    """
    mkdir -p "\$(dirname '${out}')"
    onsite localize \\
        -i '${mzml}' \\
        -d '${psm}' \\
        -o '${out}' \\
        --ptm '${meta.ptm}' \\
        --score lucxor \\
        --activation HCD \\
        --add-neutral-losses \\
        --fragment-mass-tolerance 0.02 \\
        --fragment-mass-unit Da \\
        --threads ${task.cpus}
    """

    stub:
    def out = "groups/${meta.group}/onsite/${meta.run}.${meta.ptm.replace(':', '_')}.psm.parquet"
    """
    mkdir -p "\$(dirname '${out}')"
    touch '${out}'
    """
}
