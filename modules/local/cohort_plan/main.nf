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
    """
    echo '{"units": []}' > plan.json
    """
}
