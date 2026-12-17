#!/usr/bin/env python3
"""List the downstream steps of an andes cohort plan: onsite localization per group and site PTM.

A site PTM is recognised by its Unimod accession (names resolved through unimod.py) among
a run's variable modifications, the `mods.variable` labels andes records in the plan (from
the SDRF, an override or the config). Each entry holds the runs of one group that search the
PTM; TMT groups are marked `label_swap`. A run's `args` are never read.
"""

import argparse
import json
import sys

import unimod

SITE_PTMS = [
    ("UNIMOD:21", "STY"),
    ("UNIMOD:1", "K"),
    ("UNIMOD:121", "K"),
]


def variable_mods(run):
    """The variable modification labels of a plan run (`mods.variable`)."""
    mods = run.get("mods")
    if not isinstance(mods, dict) or not isinstance(mods.get("variable"), list):
        sys.exit(f"downstream.py: run {run.get('run')} has no `mods.variable` list in the plan; "
                 "write the plan with an andes that records it")
    return mods["variable"]


def site_ptms(mods):
    """The (accession, residues) of the site PTMs among `mods`."""
    found = []
    for mod in mods:
        resolved = unimod.resolve(mod)
        if resolved is None:
            continue
        where = unimod.split(mod)[1]
        for accession, residues in SITE_PTMS:
            if resolved[0] == accession and any(r in where for r in residues) and (accession, residues) not in found:
                found.append((accession, residues))
    return found


def onsite_entries(plan):
    kinds = {g["name"]: g.get("kind") for g in plan.get("groups", [])}
    entries = {}
    for run in plan.get("runs", []):
        for accession, residues in site_ptms(variable_mods(run)):
            key = (run["group"], accession)
            entry = entries.setdefault(key, {
                "group": run["group"],
                "ptm": accession,
                "residues": residues,
                "runs": [],
                "label_swap": kinds.get(run["group"]) == "tmt",
            })
            if run["run"] not in entry["runs"]:
                entry["runs"].append(run["run"])
    order = {accession: i for i, (accession, _) in enumerate(SITE_PTMS)}
    return sorted(entries.values(), key=lambda e: (e["group"], order[e["ptm"]]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True, help="andes cohort plan.json")
    parser.add_argument("--out", required=True, help="downstream.json to write")
    args = parser.parse_args()
    with open(args.plan) as fh:
        plan = json.load(fh)
    with open(args.out, "w") as fh:
        json.dump({"onsite": onsite_entries(plan)}, fh, indent=2)
        fh.write("\n")


if __name__ == "__main__":
    main()
