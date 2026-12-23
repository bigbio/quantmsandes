#!/usr/bin/env python3
"""Count the localized sites of one PTM in a group from its onsite PSM tables.

A PSM counts when it is localized: either its LucXor local FLR (the largest
`onsite_lucxor_local_flr` over its candidates of the PTM) is at most 0.01, or it carries no local
FLR and is unambiguous. onsite writes no FLR when the PTM sites can only be on the positions the
PSM has, so a PSM without FLR counts only when every candidate of the PTM on the PTM's residues is
`assigned` (no unassigned alternative position); with an unassigned alternative it is skipped. Its
sites are the candidates of the PTM with `assigned` true on one of the PTM's residues. The
proteins of a PSM come from the group's PSM files (row `feature_id` across them, see site_inputs.py); a site's
protein position is the first exact match of the peptide in the FASTA protein plus its position in
the peptide. Writes one row per (protein, residue, position) with the number of PSMs and of
distinct studies (the plan runs' projects).
"""

import argparse
import csv
import json
import sys
from collections import defaultdict

import pyarrow.parquet as pq

FLR_MAX = 0.01
FLR_SCORE = "onsite_lucxor_local_flr"


def read_fasta(path):
    proteins = {}
    name = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    proteins[name] = "".join(chunks)
                name = line[1:].split()[0] if len(line) > 1 else ""
                chunks = []
            elif name is not None:
                chunks.append(line)
    if name is not None:
        proteins[name] = "".join(chunks)
    return proteins


def read_proteins(paths):
    """The protein ids of each row of the PSM files, read one after the other, by 0-based row."""
    proteins = []
    for path in paths:
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            if "proteinIds" not in header:
                sys.exit(f"sites.py: {path}: no proteinIds column")
            first = header.index("proteinIds")
            proteins.extend([p for p in line.rstrip("\n").split("\t")[first:] if p] for line in fh)
    return proteins


def local_flr(candidates, ptm):
    values = [s["score_value"] for c in candidates if c["accession"] == ptm
              for s in (c["scores"] or []) if s["score_name"] == FLR_SCORE and s["score_value"] is not None]
    return max(values) if values else None


def on_residues(aa, residues):
    """Whether a candidate's amino acid is one of the PTM's residues; an empty or missing one
    is not."""
    return isinstance(aa, str) and len(aa) == 1 and aa in residues


def unambiguous(candidates, ptm, residues):
    """Whether every candidate of the PTM on the PTM's residues is assigned, and there is one."""
    own = [c for c in candidates if c["accession"] == ptm and on_residues(c["amino_acid"], residues)]
    return bool(own) and all(c["assigned"] for c in own)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--onsite", nargs="*", default=[], help="onsite output PSM tables of the group")
    parser.add_argument("--psms", nargs="+", required=True,
                        help="the PSM files given to site_inputs.py, in the same order")
    parser.add_argument("--fasta", required=True, help="protein database")
    parser.add_argument("--plan", required=True, help="andes cohort plan.json (run projects)")
    parser.add_argument("--ptm", required=True, help="Unimod accession, e.g. UNIMOD:21")
    parser.add_argument("--residues", required=True, help="residues the PTM is localized on, e.g. STY")
    parser.add_argument("--out", required=True, help="sites TSV to write")
    args = parser.parse_args()

    with open(args.plan) as fh:
        project = {r["run"]: r.get("project") for r in json.load(fh).get("runs", [])}
    proteins_of = read_proteins(args.psms)
    fasta = read_fasta(args.fasta) if args.onsite else {}

    psms = defaultdict(int)
    studies = defaultdict(set)
    unplaced = 0
    for path in args.onsite:
        table = pq.read_table(path)
        if table.num_rows == 0:
            continue
        cols = ["feature_id", "sequence", "run_file_name", "modification_candidates"]
        for r in table.select(cols).to_pylist():
            candidates = r["modification_candidates"] or []
            flr = local_flr(candidates, args.ptm)
            if flr is None:
                if not unambiguous(candidates, args.ptm, args.residues):
                    continue
            elif flr > FLR_MAX:
                continue
            if r["run_file_name"] not in project:
                sys.exit(f"sites.py: {path}: run {r['run_file_name']} is not in the plan {args.plan}")
            sites = {(c["position"], c["amino_acid"]) for c in candidates
                     if c["accession"] == args.ptm and c["assigned"] and on_residues(c["amino_acid"], args.residues)}
            for protein in proteins_of[r["feature_id"]]:
                start = fasta.get(protein, "").find(r["sequence"])
                if start < 0:
                    unplaced += 1
                    continue
                for position, aa in sites:
                    key = (protein, aa, start + position)
                    psms[key] += 1
                    studies[key].add(project.get(r["run_file_name"]))
    if unplaced:
        print(f"sites.py: {unplaced} (PSM, protein) pair(s) whose peptide is not in the FASTA protein",
              file=sys.stderr)

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["protein", "residue", "position", "psms", "studies"])
        for key in sorted(psms, key=lambda k: (k[0], k[2], k[1])):
            w.writerow([*key, psms[key], len(studies[key])])


if __name__ == "__main__":
    main()
