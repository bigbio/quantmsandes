#!/usr/bin/env python3
"""Write the andes cohort config from quantms-style pipeline parameters."""

import argparse
import sys
from pathlib import Path

import yaml


def is_sdrf(path):
    """An SDRF is named *.sdrf[.tsv] or starts with the 'source name' column."""
    if ".sdrf" in path.name:
        return True
    with open(path) as fh:
        first = fh.readline().split("\t")[0].strip().lower()
    return first == "source name"


def sdrf_project(path):
    name = path.name
    for ext in (".tsv", ".txt", ".csv"):
        if name.endswith(ext):
            name = name[: -len(ext)]
    if name.endswith(".sdrf"):
        name = name[: -len(".sdrf")]
    return name


def read_sdrfs(input_path):
    """Return [{project, sdrf}] for one SDRF or a project<TAB>sdrf listing."""
    path = Path(input_path).resolve()
    if is_sdrf(path):
        return [{"project": sdrf_project(path), "sdrf": str(path)}]
    entries = []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            cols = line.split("\t")
            if len(cols) < 2 or not cols[0].strip() or not cols[1].strip():
                sys.exit(f"{path}:{n}: expected 'project<TAB>sdrf'")
            project, sdrf = cols[0].strip(), cols[1].strip()
            if n == 1 and (project, sdrf) == ("project", "sdrf"):
                continue
            sdrf_path = Path(sdrf)
            if not sdrf_path.is_absolute():
                sdrf_path = path.parent / sdrf_path
            entries.append({"project": project, "sdrf": str(sdrf_path)})
    if not entries:
        sys.exit(f"{path}: no projects listed")
    return entries


def staged_sdrfs(entries, sdrf_dir):
    """The entries with each SDRF at <sdrf_dir>/<project>.sdrf.tsv, where the task staged it."""
    out = []
    for e in entries:
        staged = Path(sdrf_dir) / f"{e['project']}.sdrf.tsv"
        if not staged.is_file():
            sys.exit(f"{staged}: the SDRF of project {e['project']} was not staged")
        out.append({"project": e["project"], "sdrf": str(staged)})
    return out


def merge(base, over):
    """Deep-merge mappings; values in `over` win."""
    out = dict(base)
    for key, val in over.items():
        if isinstance(val, dict) and isinstance(out.get(key), dict):
            out[key] = merge(out[key], val)
        else:
            out[key] = val
    return out


def build(args):
    user = {}
    if args.andes_config:
        with open(args.andes_config) as fh:
            user = yaml.safe_load(fh)
        if not isinstance(user, dict):
            sys.exit(f"{args.andes_config}: the andes config must be a YAML mapping")
    cohort_params = {
        "name": args.name,
        "data_dir": args.root_folder,
        "output_dir": ".",
        "run_name": "{project}.{stem}",
        "index_cache_dir": args.index_cache_dir,
        "sdrfs": read_sdrfs(args.input),
    }
    if args.cohort_fdr is not None:
        cohort_params["fdr"] = args.cohort_fdr
    if args.cohort_candidate_fdr is not None:
        cohort_params["candidate_fdr"] = args.cohort_candidate_fdr
    if args.sdrf_dir:
        cohort_params["sdrfs"] = staged_sdrfs(cohort_params["sdrfs"], args.sdrf_dir)
    params = {"io": {"database": args.database}, "cohort": cohort_params}
    cfg = merge(user, params)
    cohort = cfg["cohort"]
    for key in ("overrides", "exclude"):
        if key in cohort and not cohort[key]:
            del cohort[key]
    return cfg


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, help="one SDRF, or a TSV of project<TAB>sdrf")
    ap.add_argument("--root-folder", required=True)
    ap.add_argument("--database", required=True)
    ap.add_argument("--andes-config")
    ap.add_argument("--name", required=True)
    ap.add_argument("--index-cache-dir", required=True)
    ap.add_argument(
        "--sdrf-dir",
        help="folder holding each project's SDRF as <project>.sdrf.tsv; the config names "
        "them there, relative to its own folder when the folder is relative",
    )
    ap.add_argument(
        "--cohort-fdr",
        choices=["pooled", "dataset"],
        help="cohort.fdr: one rescoring of the whole group, or one per dataset with a cohort-level FDR",
    )
    ap.add_argument("--cohort-candidate-fdr", type=float, help="cohort.candidate_fdr: PSM q cut of each dataset")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    with open(args.out, "w") as fh:
        yaml.safe_dump(build(args), fh, sort_keys=False)


if __name__ == "__main__":
    main()
