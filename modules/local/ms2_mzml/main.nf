process MS2_MZML {
    tag "${run}"
    label 'process_low'

    container "${params.trfp_container ?: ''}"

    input:
    tuple val(run), path(raw)

    output:
    tuple val(run), path("${run}.mzML"), emit: mzml

    script:
    """
    ${onlyRaw(raw)}
    ThermoRawFileParser.sh -i='${raw}' -b='${run}.mzML' -f=1 -L=2
    """

    stub:
    """
    ${onlyRaw(raw)}
    touch '${run}.mzML'
    """
}

/** A shell check that stops the task unless `raw` is a Thermo .raw file. */
def onlyRaw(raw) {
    return "case '${raw}' in *.raw|*.RAW) ;; *) echo 'MS2_MZML: ${raw}: only Thermo .raw is supported for onsite' >&2; exit 1 ;; esac"
}
