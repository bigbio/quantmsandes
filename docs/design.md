# quantmsandes design

## 1. Summary

quantmsandes is an independent pipeline of the quantms ecosystem for exploratory DDA
proteomics with the [andes](https://github.com/bigbio/andes) search engine. It runs in cohort
mode: the whole input is planned once by `andes cohort plan`, and every unit of the plan
becomes a Nextflow task. The pipeline schedules; andes decides what each unit does.

quantms stays the production pipeline and quantmsdiann the DIA-NN pipeline. quantmsandes
shares their input conventions (SDRF) and parameter names, not their code paths. Parameters
that only andes has are prefixed `andes_`.

Cohort mode requires an andes build with `andes cohort` (`plan`, `search`, `stage`).

## 2. Scope

| In scope | Not in scope |
| -------- | ------------ |
| DDA label-free (LFQ) with match-between-runs, DDA TMT | DIA (use quantmsdiann) |
| One SDRF or a list of SDRFs (a cohort) | MSstats export |
| Site localization of phospho (STY), acetyl (K) and GG (K) | Peptide and protein quantities for analysis: run mokume on the QPX feature files |
|  | Groups without QPX tables: identification-only DDA (`quant: {lfq: false}`) and crosslinking; the pipeline stops at planning and names them |

## 3. Task graph

```mermaid
flowchart TD
    IN["--input (SDRF or TSV of SDRFs), --root_folder, --database, --andes_config"] --> CC[COHORT_CONFIG]
    CC -->|cohort.yaml| CP[COHORT_PLAN]
    CP -->|plan.json| U["Plan.units: one map per unit"]
    U --> S1["ANDES_SEARCH: first run of each group"]
    S1 -->|index cache written| SR["ANDES_SEARCH: other runs"]
    S1 --> R
    SR --> R["ANDES_STAGE: rescore (per group)"]
    R --> L["ANDES_STAGE: library (per group)"]
    L --> E["ANDES_STAGE: extract (per run)"]
    E --> F["ANDES_STAGE: lfq-finalize or tmt-finalize"]
    F --> Q[("groups/g/qpx/: feature + protein-group parquet")]
    CP -->|plan.json| D[DOWNSTREAM]
    D -->|downstream.json| SI
    R -->|group PSM file| SI
    F -.->|finalize done| SI
    SI["SITE_INPUTS (per group, PTM)"] --> O["ONSITE per run (LucXor)"]
    CP --> M["MS2_MZML per run (Thermo .raw)"]
    M --> O
    O --> ST["SITES"]
    ST --> T[("groups/g/sites/UNIMOD_n.tsv")]
```

| Step | Task | Notes |
| ---- | ---- | ----- |
| Config | `COHORT_CONFIG` | `cohort_config.py` merges the user's andes YAML with the pipeline parameters (parameters win) into `cohort.yaml`. |
| Plan | `COHORT_PLAN` | `andes cohort plan` writes `plan.json`: runs, groups and units with `needs`, `outputs` and a `size` (threads, memory). |
| Search | `ANDES_SEARCH` | One task per run. The first search of a group runs alone and writes the group's index cache; the group's other searches start after it and read the cache. With `--search_runs_per_task` above 1, those other searches run several per `ANDES_SEARCH_MANY` task, each as its own andes process; a run that fails there is searched again alone. |
| Group stages | `ANDES_STAGE` | One task per unit after a search: rescore, library, extract (per run), then `lfq-finalize` or `tmt-finalize`. A unit starts when every unit it needs has emitted its outputs; it is given only those outputs, placed at their plan paths. The chain is at most four stages deep. |
| Site localization | `DOWNSTREAM`, `SITE_INPUTS`, `MS2_MZML`, `ONSITE`, `SITES` | See section 4. |
| Report | `MULTIQC` | Software versions and parameters. |

Scheduling rules:

- The pipeline reads only `id`, `kind`, `group`, `run`, `needs`, `outputs` and `size` of a unit
  (`lib/Plan.groovy`); the arguments of a unit stay inside andes.
- Task memory comes from the plan; a failed task retries with 1.5 and 2 times that memory.
- Every unit lists a `.done/<id>` marker among its outputs; a task that does not produce all its
  listed outputs fails.
- With `-resume`, a unit reruns only when its inputs changed or it did not finish.

## 4. Site localization

| Step | Task | What it does |
| ---- | ---- | ------------ |
| Detect | `DOWNSTREAM` | `downstream.py` lists, per group, the site PTMs among each run's variable modifications (phospho STY `UNIMOD:21`, acetyl K `UNIMOD:1`, GG K `UNIMOD:121`; names resolved through a Unimod alias table). `label_swap` records the TMT groups. |
| Select | `SITE_INPUTS` | After the group's finalize unit, keeps target PSMs at q <= 0.01 with the PTM on its residues; writes one ProForma PSM table per run. |
| Convert | `MS2_MZML` | ThermoRawFileParser, MS2 only; Thermo `.raw` only, other formats fail. |
| Localize | `ONSITE` | Per run and PTM: LucXor scoring, HCD, neutral losses, 0.02 Da fragment tolerance, local FLR. TMT groups are localized with isobaric-label swap, applied by onsite without a pipeline option (lysine-targeted PTMs only; phospho never swaps). |
| Count | `SITES` | A PSM counts when its local FLR is <= 0.01; one row per protein, residue and position with the number of PSMs and studies. |

LucXor: Fermin et al., Mol Cell Proteomics 2013, doi:10.1074/mcp.M113.028928; Fermin et al.,
Bioinformatics 2015, doi:10.1093/bioinformatics/btu788.

## 5. Inputs and parameters

| Parameter | Meaning |
| --------- | ------- |
| `--input` | One SDRF, or a TSV with columns `project` and `sdrf`. A single SDRF is a cohort of one. |
| `--root_folder` | Raw files (`.raw`, `.d`, `.d.zip`), any layout below it. |
| `--database` | Protein FASTA. |
| `--andes_config` | andes YAML: search, rescoring, quantification, `cohort.overrides`, `cohort.exclude`. |
| `--andes_index_cache_dir` | Index cache shared by all tasks. |
| `--cohort_name` | Cohort name. |
| `--andes_container`, `--onsite_container`, `--trfp_container` | Images for andes, onsite, ThermoRawFileParser. |
| `--search_runs_per_task` | Searches run at once in one task (default 1: one task per search). |
| `--search_threads_per_run`, `--search_memory_gb_per_run` | Threads and memory of each search in a task of several (default: the plan's). |

## 6. Outputs

| Path | Content |
| ---- | ------- |
| `cohort.yaml`, `plan.json`, `downstream.json` | Config, plan, and site PTMs per group. |
| `groups/<g>/qpx/` | QPX feature and protein-group parquet. |
| `groups/<g>/onsite/` | Per-run onsite PSM tables. |
| `groups/<g>/sites/UNIMOD_<n>.tsv` | Localized sites per PTM. |
| `multiqc/`, `pipeline_info/` | Report and run information. |

The andes protein intensities are not for analysis. Quantities come from
[mokume](https://github.com/bigbio/mokume) run on the published QPX feature files.

## 7. Containers

| Process | Image |
| ------- | ----- |
| `COHORT_PLAN`, `ANDES_SEARCH`, `ANDES_SEARCH_MANY`, `ANDES_STAGE` | `--andes_container` |
| `COHORT_CONFIG` | sdrf-pipelines (biocontainers) |
| `DOWNSTREAM`, `SITE_INPUTS`, `SITES` | quantms-utils (biocontainers) |
| `MS2_MZML` | `--trfp_container` |
| `ONSITE` | `--onsite_container` |

## 8. Testing

nf-test with stub runs: the plan, cohort config, localization and a two-group (TMT and LFQ)
cohort are tested without andes, including `-resume` behavior. Run
`NXF_VER=25.10.4 nf-test test --profile test`. The Python helpers in `bin/` have unit tests in
`tests/bin/`.
