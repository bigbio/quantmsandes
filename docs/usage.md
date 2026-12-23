# bigbio/quantmsandes: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

quantmsandes runs the [andes](https://github.com/bigbio/andes) search engine over a cohort: one
or more projects described by SDRF files. Cohort mode requires an andes build that provides
`andes cohort` (`plan`, `search`, `stage`); pass its image with `--andes_container`.

## Inputs

| Parameter | Required | Description |
| --------- | -------- | ----------- |
| `--input` | yes | One SDRF, or a TSV with the columns `project` and `sdrf` listing the SDRFs of a cohort. A single SDRF is a cohort of one; its project name is the file name without `.sdrf` and the extension. Relative SDRF paths in the TSV are resolved against the TSV's folder. |
| `--root_folder` | yes | Folder with the raw files (`.raw`, `.d`, `.d.zip`), in any layout below it. |
| `--database` | yes | Protein FASTA database. |
| `--andes_config` | no | andes YAML with search, rescoring, quantification and cohort settings (`cohort.overrides`, `cohort.exclude`). Pipeline parameters take precedence. |
| `--andes_index_cache_dir` | yes | Directory shared by all tasks for andes index files. |
| `--cohort_name` | no | Name of the cohort (default `cohort`). |
| `--cohort_fdr` | no | `pooled` or `dataset`: how the cohort's PSMs are rescored (default: andes' default, `pooled`). See [Dataset-level FDR](#dataset-level-fdr). |
| `--cohort_candidate_fdr` | no | PSM q-value cut of each dataset with `--cohort_fdr dataset` (default: andes' default, 0.05). |
| `--andes_container`, `--onsite_container`, `--trfp_container` | per profile | Images for andes, onsite and ThermoRawFileParser. |
| `--search_runs_per_task` | no | Number of andes searches run at once in one task (default 1). See [Several searches per task](#several-searches-per-task). |
| `--search_threads_per_run`, `--search_memory_gb_per_run` | no | Threads and memory (GB) of each search in a task of several searches (default: the plan's). |

A cohort TSV (tab-separated):

```text
project	sdrf
PXD000001	PXD000001.sdrf.tsv
PXD000002	PXD000002.sdrf.tsv
```

The full parameter list is generated from `nextflow_schema.json`; see `nextflow run bigbio/quantmsandes --help`.

## Running the pipeline

One project:

```bash
nextflow run bigbio/quantmsandes -profile singularity \
    --input PXD000001.sdrf.tsv --root_folder <RAW_FOLDER> --database proteins.fasta \
    --andes_config andes.yaml --andes_index_cache_dir <INDEX_CACHE> \
    --andes_container <ANDES_IMAGE> --outdir <OUTDIR>
```

A cohort of several projects:

```bash
nextflow run bigbio/quantmsandes -profile singularity \
    --input cohort.tsv --cohort_name my_cohort --root_folder <RAW_FOLDER> \
    --database proteins.fasta --andes_index_cache_dir <INDEX_CACHE> \
    --andes_container <ANDES_IMAGE> --onsite_container <ONSITE_IMAGE> --trfp_container <TRFP_IMAGE> \
    --outdir <OUTDIR>
```

Site localization needs `--onsite_container` and `--trfp_container`. The `slurm` profile
(SLURM with Singularity) shows the settings for a shared-filesystem cluster.

The spectrum files, the cohort config, the protein database and every project's SDRF are
staged into each task that reads them (the SDRFs as `sdrf/<project>.sdrf.tsv`), and andes
reads those staged copies. Two folders are still read by their paths and must be visible to
the tasks: `--root_folder`, which planning lists to find each run's spectrum file, and
`--andes_index_cache_dir`, the index cache the searches share. Executors that cannot see
them (for example cloud batch without a shared filesystem) are not supported yet.

### Several searches per task

By default each andes search is its own task, with the threads and memory the plan gives a
search. With `--search_runs_per_task N` (N above 1), the searches of a group after its first
one run N per task: each as its own `andes cohort search` process, all at once, with
`--search_threads_per_run` threads each and its own log in `logs/<run>.log`. The task asks
for N times the threads and N times `--search_memory_gb_per_run`. This fits several smaller
searches on one node, for example 12 searches of 4 threads on a 48-core node:

```bash
--search_runs_per_task 12 --search_threads_per_run 4 --search_memory_gb_per_run 8
```

The first search of each group still runs alone, before the others, since it writes the
group's index cache. A search that fails in a task of several does not fail the others: the
task lists it in `failed.txt`, and the pipeline searches that run again alone, with the plan's
threads and memory and the usual retries.

### Dataset-level FDR

By default andes rescores all projects of a group together. With `--cohort_fdr dataset`, each
project is rescored on its own and keeps its PSMs at q <= `--cohort_candidate_fdr`; andes then
sets one cohort-level FDR over all of them, at peptide level (per enrichment class) and at
protein level, while quantification stays per project; site-level localization is not
FDR-controlled at the cohort level. The output then holds, for each project,
`groups/<group>/<project>/qpx/`, plus `groups/<group>/<group>.cohort.fdr.tsv` with the counts
of the cohort FDR. Site localization reads the PSMs each project keeps at the cohort FDR.
Dataset mode needs an andes with `andes cohort fdr`.

This will launch the pipeline with the chosen configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run bigbio/quantmsandes -profile singularity -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './cohort.tsv'
root_folder: '/data/raw'
database: './proteins.fasta'
andes_index_cache_dir: '/data/index'
andes_container: 'andes.sif'
outdir: './results/'
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

## Resuming

`-resume` reruns only the units whose inputs changed or that did not finish; finished searches
and group stages are reused. Searches retry twice with 1.5 and 2 times the planned memory.

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull bigbio/quantmsandes
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [bigbio/quantmsandes releases page](https://github.com/bigbio/quantmsandes/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
