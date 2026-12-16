# bigbio/quantmsandes: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - [date]

Initial release of bigbio/quantmsandes, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Cohort mode: `--input` takes one SDRF or a TSV of SDRFs; `COHORT_CONFIG` and `COHORT_PLAN` (`andes cohort plan`) turn it into a plan, and each unit runs as its own task (`andes cohort search` per run, `andes cohort stage` per group unit). Requires an andes build with `andes cohort`.
- QPX feature and protein-group parquet per group under `groups/<g>/qpx/`.
- Site localization with onsite (LucXor) for phospho (STY), acetyl (K) and GG (K), written to `groups/<g>/sites/UNIMOD_<n>.tsv`.
- Parameters `--root_folder`, `--database`, `--andes_config`, `--cohort_name`, `--andes_index_cache_dir`, `--andes_container`, `--onsite_container`, `--trfp_container`; a `codon` SLURM profile.

<!-- Evidence tables for this release are added to the pull request text, not here. -->

### `Fixed`

### `Dependencies`

### `Deprecated`
