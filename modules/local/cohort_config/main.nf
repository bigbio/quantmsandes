process COHORT_CONFIG {
    tag "${name}"
    label 'process_single'

    conda 'bioconda::sdrf-pipelines=0.1.5'
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/sdrf-pipelines:0.1.5--pyhdfd78af_0' :
        'quay.io/biocontainers/sdrf-pipelines:0.1.5--pyhdfd78af_0'}"

    input:
    path input
    tuple val(sdrf_projects), path(sdrfs, stageAs: 'sdrf_in*/*')
    val root_folder
    path database
    path andes_config
    val name
    val index_cache_dir

    output:
    path "cohort.yaml", emit: config

    script:
    def config_arg = andes_config.name != 'NO_FILE' ? "--andes-config ${andes_config}" : ''
    def place = Sdrfs.place(sdrf_projects, sdrfs)
    def fdr_args = [
        params.cohort_fdr ? "--cohort-fdr '${params.cohort_fdr}'" : '',
        params.cohort_candidate_fdr != null ? "--cohort-candidate-fdr ${params.cohort_candidate_fdr}" : '',
    ].findAll { a -> a }.join(' ')
    """
    ${place}
    cohort_config.py \\
        --input ${input} \\
        --sdrf-dir sdrf \\
        --root-folder '${root_folder}' \\
        --database '${database}' \\
        ${config_arg} \\
        ${fdr_args} \\
        --name '${name}' \\
        --index-cache-dir '${index_cache_dir}' \\
        --out cohort.yaml
    """

    stub:
    def place = Sdrfs.place(sdrf_projects, sdrfs)
    """
    ${place}
    touch cohort.yaml
    """
}
