# bigbio/quantmsandes: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - [date]

Initial release of bigbio/quantmsandes, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Cohort mode: `--input` takes one SDRF or a TSV of SDRFs; `COHORT_CONFIG` and `COHORT_PLAN` (`andes cohort plan`) turn it into a plan, and each unit runs as its own task (`andes cohort search` per run, `andes cohort stage` per group unit). Requires an andes build with `andes cohort`.
- QPX feature and protein-group parquet per group under `groups/<g>/qpx/`.
- Site localization with onsite (LucXor) for phospho (STY), acetyl (K) and GG (K), written to `groups/<g>/sites/UNIMOD_<n>.tsv`.
- The protein database and each project's SDRF are staged into the tasks that read them (`andes cohort search --database`, `andes cohort stage --database --sdrf <project>=sdrf/<project>.sdrf.tsv`); planning reads its own copies of the config and the SDRFs. Requires an andes build with these flags.
- Dataset-level cohort FDR: `--cohort_fdr dataset` (and `--cohort_candidate_fdr`) rescores each project of a TMT group on its own, then andes sets one cohort-level FDR; site localization reads the cohort-accepted PSMs of every project, and each project's QPX views are written under `groups/<g>/<p>/qpx/`. Requires an andes build with `andes cohort fdr`.
- Parameters `--root_folder`, `--database`, `--andes_config`, `--cohort_name`, `--andes_index_cache_dir`, `--andes_container`, `--onsite_container`, `--trfp_container`; a `slurm` profile (SLURM with Singularity).

### `Fixed`

### `Dependencies`

### `Deprecated`
