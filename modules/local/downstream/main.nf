process DOWNSTREAM {
    tag "${plan_json.simpleName}"
    label 'process_single'

    conda 'bioconda::quantms-utils=0.0.25'
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/quantms-utils:0.0.25--pyh106432d_0' :
        'biocontainers/quantms-utils:0.0.25--pyh106432d_0'}"

    input:
    path plan_json

    output:
    path "downstream.json", emit: json

    script:
    """
    downstream.py --plan ${plan_json} --out downstream.json
    """

    stub:
    """
    downstream.py --plan ${plan_json} --out downstream.json
    """
}
