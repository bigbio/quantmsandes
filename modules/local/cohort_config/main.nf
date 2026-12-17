process COHORT_CONFIG {
    tag "${name}"
    label 'process_single'

    conda 'bioconda::sdrf-pipelines=0.1.5'
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/sdrf-pipelines:0.1.5--pyhdfd78af_0' :
        'quay.io/biocontainers/sdrf-pipelines:0.1.5--pyhdfd78af_0'}"

    input:
    path input
    val root_folder
    val database
    path andes_config
    val name
    val index_cache_dir

    output:
    path "cohort.yaml", emit: config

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
    """

    stub:
    """
    touch cohort.yaml
    """
}
