//
// Runs the units of an andes cohort plan: one ANDES_SEARCH task per run (or, with
// --search_runs_per_task above 1, one ANDES_SEARCH_MANY task per that many runs of a group),
// one ANDES_STAGE task per group unit, each started once every unit it needs has emitted
// its outputs.
//

include { ANDES_SEARCH as ANDES_SEARCH_FIRST } from '../../../modules/local/andes_search/main'
include { ANDES_SEARCH as ANDES_SEARCH_REST  } from '../../../modules/local/andes_search/main'
include { ANDES_SEARCH_MANY                  } from '../../../modules/local/andes_search_many/main'
include { ANDES_STAGE  as ANDES_STAGE_1      } from '../../../modules/local/andes_stage/main'
include { ANDES_STAGE  as ANDES_STAGE_2      } from '../../../modules/local/andes_stage/main'
include { ANDES_STAGE  as ANDES_STAGE_3      } from '../../../modules/local/andes_stage/main'
include { ANDES_STAGE  as ANDES_STAGE_4      } from '../../../modules/local/andes_stage/main'

workflow COHORT {

    take:
    units       // channel: one map per plan unit (Plan.units)
    cohort_yaml // channel: value, cohort.yaml
    plan_json   // channel: value, plan.json
    database    // channel: value, protein database
    sdrfs       // channel: value, [ [projects], [SDRF files] ] (Sdrfs.read)

    main:
    def ch_info = units.toList().flatMap { all -> rank(all) }
    //
    // Each run's spectrum file by run id; a search stages its run's file as a task input.
    //
    def ch_spectra = plan_json.map { plan -> Plan.runs(plan).collectEntries { r -> [(r.run): r.file] } }

    //
    // The first search of each group runs alone: it writes the group's index cache, which
    // the group's other searches then read.
    //
    ANDES_SEARCH_FIRST(
        withSpectrum(ch_info.filter { i -> i.depth == 0 && i.first }.map { i -> i.unit }, ch_spectra)
            .combine(cohort_yaml)
            .combine(plan_json)
            .combine(database)
    )
    def ch_warm = ANDES_SEARCH_FIRST.out.outputs.map { unit, _files -> [unit.group] }
    def ch_rest = ch_info.filter { i -> i.depth == 0 && !i.first }.map { i -> i.unit }
    def runsPerTask = (params.search_runs_per_task ?: 1) as int
    def ch_searched
    if (runsPerTask == 1) {
        ANDES_SEARCH_REST(
            withSpectrum(
                ch_rest.map { unit -> [unit.group, unit] }
                    .combine(ch_warm, by: 0)
                    .map { _group, unit -> unit },
                ch_spectra
            )
                .combine(cohort_yaml)
                .combine(plan_json)
                .combine(database)
        )
        ch_searched = ANDES_SEARCH_REST.out.outputs
    }
    else {
        //
        // The other searches of a group, runsPerTask at a time in plan order; a run whose
        // search failed there is searched again alone.
        //
        def ch_batches = ch_rest.toList().flatMap { all ->
            all.groupBy { u -> u.group }.values().collectMany { us -> us.collate(runsPerTask) }
        }
        ANDES_SEARCH_MANY(
            withSpectra(
                ch_batches.map { batch -> [batch[0].group, batch] }
                    .combine(ch_warm, by: 0)
                    .map { _group, batch -> batch },
                ch_spectra
            )
                .combine(cohort_yaml)
                .combine(plan_json)
                .combine(database)
        )
        def ch_split = ANDES_SEARCH_MANY.out.searched
            .flatMap { batch, failed, files -> splitSearched(batch, failed, files) }
            .branch { _unit, files ->
                done: files != null
                failed: true
            }
        ANDES_SEARCH_REST(
            withSpectrum(ch_split.failed.map { unit, _files -> unit }, ch_spectra)
                .combine(cohort_yaml)
                .combine(plan_json)
                .combine(database)
        )
        ch_searched = ch_split.done.mix(ANDES_SEARCH_REST.out.outputs)
    }
    def ch_outputs = ANDES_SEARCH_FIRST.out.outputs.mix(ch_searched)

    ANDES_STAGE_1(stageInputs(ch_info, 1, ch_outputs, cohort_yaml, plan_json, database, sdrfs))
    ch_outputs = ch_outputs.mix(ANDES_STAGE_1.out.outputs)
    ANDES_STAGE_2(stageInputs(ch_info, 2, ch_outputs, cohort_yaml, plan_json, database, sdrfs))
    ch_outputs = ch_outputs.mix(ANDES_STAGE_2.out.outputs)
    ANDES_STAGE_3(stageInputs(ch_info, 3, ch_outputs, cohort_yaml, plan_json, database, sdrfs))
    ch_outputs = ch_outputs.mix(ANDES_STAGE_3.out.outputs)
    ANDES_STAGE_4(stageInputs(ch_info, 4, ch_outputs, cohort_yaml, plan_json, database, sdrfs))
    ch_outputs = ch_outputs.mix(ANDES_STAGE_4.out.outputs)

    emit:
    outputs = ch_outputs // channel: [ unit, [ outputs ] ] of every finished unit
}

/** Each search unit with its run's spectrum file, from the run id -> file map `spectra`. */
def withSpectrum(searches, spectra) {
    return searches.combine(spectra).map { unit, files -> [unit, spectrumOf(unit, files)] }
}

/** The spectrum file of search unit `unit`, from the run id -> file map `files`. */
def spectrumOf(unit, files) {
    if (!files.containsKey(unit.run)) {
        error("Plan unit ${unit.id} searches run ${unit.run}, which the plan's runs lack")
    }
    return file(files[unit.run])
}

/** Each list of search units of `searches` with its runs' spectrum files, in the same order. */
def withSpectra(searches, spectra) {
    // Wrapped, so that combine does not take the list of units for a tuple.
    return searches.map { units -> [units] }.combine(spectra).map { units, files ->
        [units, units.collect { unit -> spectrumOf(unit, files) }]
    }
}

/**
 * Each unit of an ANDES_SEARCH_MANY task with its outputs among `files`, or with null when
 * its run is listed in `failed` (failed.txt).
 */
def splitSearched(List units, failed, files) {
    def failedRuns = failed.readLines().findAll { l -> l } as Set
    def list = files instanceof List ? files : [files]
    return units.collect { unit ->
        if (failedRuns.contains(unit.run)) {
            return [unit, null]
        }
        [unit, unit.outputs.collect { rel ->
            def found = list.find { f -> f.toString().endsWith("/${rel}") }
            if (found == null) {
                error("Plan unit ${unit.id} finished without its output ${rel}")
            }
            found
        }]
    }
}

/** The deepest chain of group units after a search: rescore, library, extract, finalize. */
def maxDepth() {
    return 4
}

/**
 * Each unit with its depth (0 for a search, else one more than its deepest need), the
 * units whose outputs its task stages (sorted), and whether it is the first search of its
 * group in plan order. A group unit stages every unit it depends on directly or through
 * others; a per-run unit (extract) stages its run-less ancestors and only its own run's
 * search, since it reads nothing of the group's other runs.
 */
def rank(List<Map> all) {
    def byId = all.collectEntries { u -> [(u.id): u] }
    def memo = [:]
    def firsts = all.findAll { u -> u.kind == 'search' }
        .groupBy { u -> u.group }
        .collect { _group, searches -> searches[0].id } as Set
    return all.collect { u ->
        def (depth, ancestors) = depthOf(u.id, byId, memo, [] as Set)
        if (depth > maxDepth()) {
            error("Plan unit ${u.id} is ${depth} stages after a search; the pipeline runs at most ${maxDepth()}")
        }
        def staged = ancestors.findAll { a -> u.run == null || byId[a].run == null || byId[a].run == u.run }
        def missing = u.needs.findAll { n -> !staged.contains(n) }
        if (missing) {
            error("Plan unit ${u.id} needs ${missing.join(', ')} of another run")
        }
        [unit: u, depth: depth, staged: staged.sort(), first: firsts.contains(u.id)]
    }
}

/** The depth and the ancestors of unit `id`; `path` holds the units being visited. */
def depthOf(String id, Map byId, Map memo, Set path) {
    if (memo.containsKey(id)) {
        return memo[id]
    }
    if (path.contains(id)) {
        error("Plan unit ${id} depends on itself")
    }
    def unit = byId[id]
    if (unit == null) {
        error("A plan unit needs ${id}, which the plan lacks")
    }
    def depth = 0
    def ancestors = [] as Set
    unit.needs.each { n ->
        def (d, a) = depthOf(n, byId, memo, path + id)
        depth = Math.max(depth, d + 1)
        ancestors.add(n)
        ancestors.addAll(a)
    }
    memo[id] = [depth, ancestors as List]
    return memo[id]
}

/**
 * The inputs of the stage units at `depth`: each unit with the outputs of the units it
 * stages, as paths relative to the cohort root and the files in the same order, then the
 * database and the projects' SDRFs. A unit is emitted only once all of them have arrived,
 * joined on unit id.
 */
def stageInputs(info, int depth, outputs, cohort_yaml, plan_json, database, sdrfs) {
    def ch_placed = outputs.map { unit, files ->
        def list = files instanceof List ? files : [files]
        [unit.id, unit.outputs.collect { rel ->
            def found = list.find { f -> f.toString().endsWith("/${rel}") }
            if (found == null) {
                error("Plan unit ${unit.id} finished without its output ${rel}")
            }
            [rel, found]
        }]
    }
    return info.filter { i -> i.depth == depth }
        .flatMap { i -> i.staged.collect { a -> [a, i] } }
        .combine(ch_placed, by: 0)
        .map { _id, i, placed -> [groupKey(i.unit.id, i.staged.size()), i.unit, placed] }
        .groupTuple()
        .map { _key, us, placed ->
            def all = placed.collectMany { p -> p }.sort { p -> p[0] }
            [us[0], all.collect { p -> p[0] }, all.collect { p -> p[1] }]
        }
        .combine(cohort_yaml)
        .combine(plan_json)
        .combine(database)
        .combine(sdrfs)
        .map { unit, layout, files, config, plan, fasta, projects, sdrfFiles ->
            [unit, config, plan, layout, files, fasta, projects, sdrfFiles]
        }
}
