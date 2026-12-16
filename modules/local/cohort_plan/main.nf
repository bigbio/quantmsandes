process COHORT_PLAN {
    tag "${name}"
    label 'process_single'

    container "${params.andes_container ?: ''}"

    input:
    path input
    val root_folder
    val database
    path andes_config
    val name
    val index_cache_dir

    output:
    path "cohort.yaml", emit: config
    path "plan.json",   emit: plan

    script:
    def config_arg = andes_config.name != 'NO_FILE' ? "--andes-config ${andes_config}" : ''
    """
    cohort_config.py \\
        --input ${input} \\
        --root-folder '${root_folder}' \\
        --database '${database}' \\
        ${config_arg} \\
        --name '${name}' \\
        --index-cache-dir '${index_cache_dir}' \\
        --out cohort.yaml

    andes cohort plan cohort.yaml --output plan.json
    """

    stub:
    """
    touch cohort.yaml
    echo '{"cohort": "${name}", "units": []}' > plan.json
    """
}
