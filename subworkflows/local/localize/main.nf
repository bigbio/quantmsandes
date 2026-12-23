//
// Site-level PTM localization with onsite: for each group and site PTM listed in
// downstream.json, the group's confident PTM PSMs are localized run by run once the
// group's finalize unit has emitted, then counted per protein site.
//

include { DOWNSTREAM  } from '../../../modules/local/downstream/main'
include { SITE_INPUTS } from '../../../modules/local/site_inputs/main'
include { MS2_MZML    } from '../../../modules/local/ms2_mzml/main'
include { ONSITE      } from '../../../modules/local/onsite/main'
include { SITES       } from '../../../modules/local/sites/main'

workflow LOCALIZE {

    take:
    outputs   // channel: [ unit, [ outputs ] ] of every finished plan unit
    plan_json // channel: value, plan.json
    fasta     // channel: value, protein database

    main:
    DOWNSTREAM(plan_json)
    def ch_entries = DOWNSTREAM.out.json.flatMap { json -> new groovy.json.JsonSlurper().parse(json.toFile()).onsite }

    //
    // The group's pooled PSM file, emitted once its finalize unit has finished.
    //
    def ch_psms = outputs
        .filter { unit, _files -> unit.kind == 'rescore' }
        .map { unit, files ->
            def found = asList(files).find { f -> f.name == "${unit.group}.target.psms.txt" }
            if (found == null) {
                error("Plan unit ${unit.id} finished without ${unit.group}.target.psms.txt")
            }
            [unit.group, found]
        }
    def ch_finalized = outputs
        .filter { unit, _files -> unit.kind.endsWith('finalize') }
        .map { unit, _files -> [unit.group, true] }
    def ch_ready = ch_psms.join(ch_finalized).map { group, psms, _done -> [group, psms] }

    def ch_site_inputs = ch_entries.map { e -> [e.group, e] }
        .combine(ch_ready, by: 0)
        .map { _group, e, psms -> [e, psms] }
    SITE_INPUTS(ch_site_inputs.combine(plan_json))

    MS2_MZML(
        ch_entries.flatMap { e -> e.runs }
            .unique()
            .map { run -> [run] }
            .join(plan_json.flatMap { plan -> Plan.runs(plan) }.map { r -> [r.run, file(r.file)] })
    )

    def ch_tables = SITE_INPUTS.out.psms.map { e, files -> [e, asList(files)] }
    ONSITE(
        ch_tables
            .flatMap { e, files ->
                files.collect { f ->
                    def run = f.name - ~/\.psm\.parquet$/
                    [run, [group: e.group, ptm: e.ptm, run: run, n: files.size()], f]
                }
            }
            .combine(MS2_MZML.out.mzml, by: 0)
            .map { _run, meta, psm, mzml -> [meta, psm, mzml] }
    )

    def ch_localized = ONSITE.out.psms
        .map { meta, f -> [groupKey(entryKey(meta), meta.n), f] }
        .groupTuple()
        .map { key, files -> [key.toString(), files] }
        .mix(ch_tables.filter { _e, files -> files.isEmpty() }.map { e, _files -> [entryKey(e), []] })
    SITES(
        ch_localized
            .join(ch_site_inputs.map { e, psms -> [entryKey(e), e, psms] })
            .map { _key, files, e, psms -> [e, files, psms] }
            .combine(fasta)
            .combine(plan_json)
    )

    emit:
    downstream = DOWNSTREAM.out.json // channel: downstream.json
    onsite     = ONSITE.out.psms     // channel: [ meta, onsite PSM table ] per run and PTM
    sites      = SITES.out.sites     // channel: [ entry, sites TSV ] per group and PTM
}

/** The key of a group and PTM. */
def entryKey(Map e) {
    return "${e.group}|${e.ptm}".toString()
}

def asList(files) {
    return files instanceof Collection ? files as List : [files]
}
